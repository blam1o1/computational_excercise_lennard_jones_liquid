#include "../include/output.h"
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <stdexcept>


std::string output_path(const Params& p, const std::string& name) { return p.output_prefix + name; }


std::ofstream open_output(const std::string& path) {
    std::ofstream file(path);
    if (!file) throw std::runtime_error("Cannot open output file: " + path);
    return file;
}


// ---------------------------------------------------------------- trajectory

void write_xyz_frame(std::ostream& os, const System& sys) {
    const std::streamsize old_precision = os.precision(12);
    const double L = sys.L;
    os << sys.N << '\n'
       << "Lattice=\"" << L << " 0 0 0 " << L << " 0 0 0 " << L
       << "\" Properties=species:S:1:pos:R:3:velo:R:3"
       << " Step=" << sys.step << " Time=" << sys.time << '\n';
    for (int i = 0; i < sys.N; ++i) {
        const Vec3& r = sys.positions[i];
        const Vec3& v = sys.velocities[i];
        os << "Ar " << r.x << ' ' << r.y << ' ' << r.z << ' ' << v.x << ' ' << v.y << ' ' << v.z << '\n';
    }
    os.precision(old_precision);
}


// ---------------------------------------------------------------- thermodynamic log

void write_thermo_header(std::ostream& os, const Params& p, const std::string& phase, double E0) {
    const double eps = epsilon_internal(p);
    os << "# " << phase << " phase: N = " << p.N << ", L = " << box_length(p) << " A, T_target = " << p.T
       << " K, dt = " << p.dt << " ps, line every " << p.thermo_every << " steps\n"
       << "# energies per particle in units of epsilon (epsilon/kB = " << p.epsilon_K << " K)\n"
       << "# H' = K + U + thermostat energy; E0 = H'(t = 0) = " << std::setprecision(10)
       << E0 / (p.N * eps) << " eps per particle\n"
       << "# DeltaE = (1/n) sum_{k=1..n} |(H'_k - E0)/E0|, accumulated every step since t = 0 (whole run)\n"
       << "# <T_kin> = running mean of T_kin = 2K/((3N-3) kB) over every step of this phase\n"
       << "#      step   time[ps]   T_kin[K] <T_kin>[K]    K/N[eps]    U/N[eps]    H'/N[eps]"
          "  (H'-E0)/|E0|        DeltaE\n";
}


void write_thermo_line(std::ostream& os, const System& sys, double H, const EnergyDrift& drift,
                       const RunningAverage& T_avg, double epsilon) {
    const double per_particle = 1.0 / (sys.N * epsilon);
    char line[256];
    std::snprintf(line, sizeof(line), "%11ld %10.4f %10.4f %10.4f %11.6f %11.6f %12.7f %13.5e %13.5e\n",
                  sys.step, sys.time, temperature(sys.velocities, sys.mass), T_avg.mean(),
                  kinetic_energy(sys.velocities, sys.mass) * per_particle,
                  sys.potential_energy * per_particle, H * per_particle, drift.deviation(H), drift.delta_E());
    os << line;
}


// ---------------------------------------------------------------- structure

void write_gr(const std::string& path, const Params& p, const RadialDistribution& rdf,
              const std::vector<double>& g) {
    std::ofstream file = open_output(path);
    file << "# radial distribution function, production phase\n"
         << "# N = " << p.N << ", L = " << rdf.L << " A, rho = " << p.N / (rdf.L * rdf.L * rdf.L)
         << " A^-3, dr = " << rdf.dr << " A, r_max = L/2 = " << rdf.r_max << " A, N_conf = " << rdf.n_conf
         << " (every " << p.sample_every << " steps)\n"
         << "# g(r_i) = h(i) / (4 pi rho r_i^2 dr N_conf N),  r_i = (i + 1/2) dr\n"
         << "# n(r) = running coordination number: neighbours within r_i + dr/2\n"
         << "#     r[A]          g(r)          n(r)\n";
    double cumulative = 0.0;
    char line[128];
    for (int i = 0; i < rdf.n_bins; ++i) {
        cumulative += static_cast<double>(rdf.histogram[i]) / (static_cast<double>(rdf.n_conf) * p.N);
        std::snprintf(line, sizeof(line), "%10.4f %13.6f %13.6f\n", rdf.r(i), g[i], cumulative);
        file << line;
    }
}


void write_sq(const std::string& path, const Params& p, const RadialDistribution& rdf,
              const std::vector<double>& q, const std::vector<double>& S) {
    std::ofstream file = open_output(path);
    file << "# static structure factor from g(r), production phase\n"
         << "# S(q) = 1 + 4 pi rho dr sum_i r_i^2 [g(r_i) - 1] sin(q r_i)/(q r_i),  r_i < r_max = L/2 = "
         << rdf.r_max << " A\n"
         << "# rho = " << p.N / (rdf.L * rdf.L * rdf.L) << " A^-3, N_conf = " << rdf.n_conf << "\n"
         << "# note: g(r) is known only to L/2, so values below ~1 A^-1 carry errors of a few 0.01\n"
         << "#   q[A^-1]          S(q)\n";
    char line[128];
    for (std::size_t k = 0; k < q.size(); ++k) {
        std::snprintf(line, sizeof(line), "%10.4f %13.6f\n", q[k], S[k]);
        file << line;
    }
}


// ---------------------------------------------------------------- transport

// one value per block, e.g. the VACF of every block at lag n
template <class F>
static MeanError over_blocks(const std::vector<TransportBlock>& blocks, F value) {
    std::vector<double> x;
    for (const TransportBlock& b : blocks) x.push_back(value(b));
    return mean_and_error(x);
}

static void write_transport_title(std::ostream& os, const Params& p, const char* what, std::size_t n_blocks) {
    os << "# " << what << ", method = " << p.method << ", N = " << p.N << ", T = " << p.T << " K, "
       << n_blocks << " independent estimates (error = standard error over them)\n";
}


// Every setting that must agree before runs may be combined. The seed, n_snapshots, n_equil and
// the analysis windows (fit_start, fit_end, visc_cutoff) are free to differ.
static std::string run_signature(const Params& p) {
    std::ostringstream s;
    s << std::setprecision(10) << "method=" << p.method << " N=" << p.N << " density=" << p.density
      << " mass=" << p.mass << " sigma=" << p.sigma << " epsilon_K=" << p.epsilon_K << " rc_sigma=" << p.rc_sigma
      << " lambda_sigma=" << p.lambda_sigma << " T=" << p.T << " nhc=" << p.nhc_M << "/" << p.nhc_tau_steps << "/"
      << p.nhc_nc << "/" << p.nhc_nsy << " dt=" << p.dt << " nve_steps=" << p.nve_steps
      << " corr_steps=" << p.corr_steps << " corr_every=" << p.corr_every;
    if (p.method != "direct") s << " origin_every=" << p.origin_every;
    if (p.method != "single") s << " snapshot_every=" << p.snapshot_every;
    else {
        s << " n_blocks=" << p.n_blocks << " energy_match=" << p.energy_match;
        if (p.energy_match) s << " energy_tol=" << p.energy_tol;
    }
    return s.str();
}


void write_correlation_blocks(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks,
                              const std::vector<unsigned>& seeds) {
    std::ofstream file = open_output(path);
    write_transport_title(file, p, "correlation functions of every snapshot/block", blocks.size());
    file << "# settings: " << run_signature(p) << "\n# seeds:";
    for (unsigned seed : seeds) file << ' ' << seed;
    file << "\n# stress ACFs of xy, xz, yz, (xx-yy)/2, (yy-zz)/2, (xx-zz)/2 in [amu/(A ps^2)]^2\n"
         << "# block      t[ps]  VACF[A^2/ps^2]       MSD[A^2]    origins"
            "          C_xy           C_xz           C_yz         C_xxyy         C_yyzz         C_xxzz\n";
    char line[256];
    for (std::size_t b = 0; b < blocks.size(); ++b) {
        const TransportBlock& B = blocks[b];
        const CorrelationCurve& c = B.curve;
        std::snprintf(line, sizeof(line), "#! snapshot %d t_snapshot %.10g E %.12g T_mean %.10g drift %.6g\n",
                      B.snapshot, B.t_snapshot, B.E, B.T_mean, B.drift);
        file << line;
        for (std::size_t n = 0; n < c.vacf.size(); ++n) {
            std::snprintf(line, sizeof(line), "%7zu %10.4f %15.8f %14.8f %10ld", b, n * p.corr_every * p.dt,
                          c.vacf[n], c.msd[n], c.count[n]);
            file << line;
            for (const std::vector<double>& s : c.stress) {
                std::snprintf(line, sizeof(line), " %14.7e", s[n]);
                file << line;
            }
            file << '\n';
        }
    }
    file.flush();
    if (!file) throw std::runtime_error("Failed while writing " + path);
}


std::vector<TransportBlock> read_correlation_blocks(const std::string& path, const Params& p,
                                                    std::vector<unsigned>& seeds) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("Cannot open " + path);
    const std::size_t n_points = static_cast<std::size_t>(p.corr_steps / p.corr_every) + 1;
    const std::string settings_key = "# settings: ", seeds_key = "# seeds:";
    std::vector<TransportBlock> blocks;
    bool settings_ok = false;
    seeds.clear();

    std::string line, word;
    while (std::getline(file, line)) {
        if (line.rfind(settings_key, 0) == 0) {
            if (line.substr(settings_key.size()) != run_signature(p))
                throw std::runtime_error(path + " was run with different settings:\n  file:  " +
                                         line.substr(settings_key.size()) + "\n  input: " + run_signature(p));
            settings_ok = true;
        } else if (line.rfind(seeds_key, 0) == 0) {
            std::istringstream row(line.substr(seeds_key.size()));
            for (unsigned seed; row >> seed;) seeds.push_back(seed);
        } else if (line.rfind("#!", 0) == 0) {
            TransportBlock b;
            std::istringstream row(line.substr(2));
            if (!(row >> word >> b.snapshot >> word >> b.t_snapshot >> word >> b.E >> word >> b.T_mean >> word >> b.drift))
                throw std::runtime_error("Bad block header in " + path + ": " + line);
            blocks.push_back(b);
        } else if (!line.empty() && line[0] != '#') {
            std::istringstream row(line);
            std::size_t b;
            double t, vacf, msd, s;
            long count;
            if (!(row >> b >> t >> vacf >> msd >> count) || b + 1 != blocks.size())
                throw std::runtime_error("Bad line in " + path + ": " + line);
            CorrelationCurve& c = blocks.back().curve;
            c.vacf.push_back(vacf);
            c.msd.push_back(msd);
            c.count.push_back(count);
            for (std::vector<double>& acf : c.stress) {
                if (!(row >> s)) throw std::runtime_error("Missing stress columns in " + path + ": " + line);
                acf.push_back(s);
            }
        }
    }
    if (!settings_ok || seeds.empty() || blocks.empty())
        throw std::runtime_error(path + " has no settings, seeds or blocks (written before viscosity was added?)");
    for (const TransportBlock& b : blocks)
        if (b.curve.vacf.size() != n_points) throw std::runtime_error(path + " is incomplete");
    return blocks;
}


void write_vacf(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks) {
    std::ofstream file = open_output(path);
    write_transport_title(file, p, "velocity autocorrelation function", blocks.size());
    file << "# C(t) = (1/N) sum_i <v_i(0) . v_i(t)>,  D(t) = (1/3) int_0^t C(t') dt'\n"
         << "#   t[ps]  C[A^2/ps^2]        error       C/C(0)   D[A^2/ps]        error\n";
    std::vector<std::vector<double>> D;
    for (const TransportBlock& b : blocks) D.push_back(green_kubo_integral(b.curve.vacf, p.corr_every * p.dt));
    const double C0 = over_blocks(blocks, [](const TransportBlock& b) { return b.curve.vacf[0]; }).mean;
    char line[128];
    for (std::size_t n = 0; n < D[0].size(); ++n) {
        const MeanError C = over_blocks(blocks, [n](const TransportBlock& b) { return b.curve.vacf[n]; });
        std::vector<double> D_n;
        for (const std::vector<double>& d : D) D_n.push_back(d[n]);
        const MeanError I = mean_and_error(D_n);
        std::snprintf(line, sizeof(line), "%9.4f %12.6f %12.6f %12.6f %11.6f %12.6f\n", n * p.corr_every * p.dt,
                      C.mean, C.error, C.mean / C0, I.mean, I.error);
        file << line;
    }
}


void write_msd(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks) {
    std::ofstream file = open_output(path);
    write_transport_title(file, p, "mean-square displacement (unwrapped positions)", blocks.size());
    file << "# D = slope / 6 over " << p.fit_start << " - " << p.fit_end << " ps\n"
         << "#   t[ps]     MSD[A^2]        error\n";
    char line[128];
    for (std::size_t n = 0; n < blocks.at(0).curve.msd.size(); ++n) {
        const MeanError M = over_blocks(blocks, [n](const TransportBlock& b) { return b.curve.msd[n]; });
        std::snprintf(line, sizeof(line), "%9.4f %12.6f %12.6f\n", n * p.corr_every * p.dt, M.mean, M.error);
        file << line;
    }
}


void write_diffusion(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks) {
    std::ofstream file = open_output(path);
    const double per_particle = 1.0 / (p.N * epsilon_internal(p));
    write_transport_title(file, p, "diffusion constant", blocks.size());
    file << "# D_VACF: integral to " << p.corr_steps * p.dt << " ps;  D_MSD: slope over " << p.fit_start << " - "
         << p.fit_end << " ps;  E = K + U at the start of the NVE run\n"
         << "# block snapshot t_snap[ps]    E/N[eps]  <T_kin>[K]  max|dE/E|  origins D_VACF[A^2/ps] D_MSD[A^2/ps]\n";
    char line[192];
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const TransportBlock& b = blocks[k];
        std::snprintf(line, sizeof(line), "%7zu %8d %10.3f %11.6f %11.4f %10.2e %8ld %14.6f %13.6f\n", k, b.snapshot,
                      b.t_snapshot, b.E * per_particle, b.T_mean, b.drift, b.curve.count[0], b.D_vacf, b.D_msd);
        file << line;
    }
    const MeanError T = over_blocks(blocks, [](const TransportBlock& b) { return b.T_mean; });
    const MeanError gk = over_blocks(blocks, [](const TransportBlock& b) { return b.D_vacf; });
    const MeanError ein = over_blocks(blocks, [](const TransportBlock& b) { return b.D_msd; });
    std::snprintf(line, sizeof(line), "# mean: <T_kin> = %.4f +- %.4f K, D_VACF = %.6f +- %.6f, D_MSD = %.6f +- %.6f A^2/ps\n",
                  T.mean, T.error, gk.mean, gk.error, ein.mean, ein.error);
    file << line;
}


void write_viscosity(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks) {
    std::ofstream file = open_output(path);
    const double dt = p.corr_every * p.dt, V = std::pow(box_length(p), 3);
    write_transport_title(file, p, "shear viscosity, Green-Kubo", blocks.size());
    file << "# C(t) = average of the six shear-stress autocorrelation functions, eqn. (13.3.18)\n"
         << "# eta(t) = V/(kB T) int_0^t C(t') dt';  the reported value is read at visc_cutoff = " << p.visc_cutoff
         << " ps\n"
         << "#   t[ps]  C[amu^2/(A^2 ps^4)]      error       C/C(0)  eta[mPa s]        error\n";
    std::vector<std::vector<double>> C, eta;
    for (const TransportBlock& b : blocks) {
        C.push_back(mean_stress_acf(b.curve));
        eta.push_back(viscosity_integral(C.back(), dt, V, p.T));
    }
    auto at_lag = [](const std::vector<std::vector<double>>& curves, std::size_t n) {
        std::vector<double> x;
        for (const std::vector<double>& c : curves) x.push_back(c[n]);
        return mean_and_error(x);
    };
    const double C0 = at_lag(C, 0).mean;
    char line[160];
    for (std::size_t n = 0; n < C[0].size(); ++n) {
        const MeanError c = at_lag(C, n), e = at_lag(eta, n);
        std::snprintf(line, sizeof(line), "%9.4f %20.8f %12.8f %12.6f %11.6f %12.6f\n", n * dt, c.mean, c.error,
                      c.mean / C0, e.mean, e.error);
        file << line;
    }
}


void write_viscosity_blocks(const std::string& path, const Params& p, const std::vector<TransportBlock>& blocks) {
    std::ofstream file = open_output(path);
    write_transport_title(file, p, "shear viscosity", blocks.size());
    file << "# integrals to visc_cutoff = " << p.visc_cutoff << " ps, mPa s;  eta = average of the six components\n"
         << "# block snapshot  <T_kin>[K]         eta          xy          xz          yz   (xx-yy)/2   (yy-zz)/2"
            "   (xx-zz)/2\n";
    char line[64];
    auto print = [&](double x) { std::snprintf(line, sizeof(line), " %11.6f", x); file << line; };
    for (std::size_t k = 0; k < blocks.size(); ++k) {
        const TransportBlock& b = blocks[k];
        std::snprintf(line, sizeof(line), "%7zu %8d %11.4f", k, b.snapshot, b.T_mean);
        file << line;
        print(b.eta);
        for (double e : b.eta_component) print(e);
        file << '\n';
    }
    const MeanError eta = over_blocks(blocks, [](const TransportBlock& b) { return b.eta; });
    file << "# mean: eta = " << eta.mean << " +- " << eta.error << " mPa s;  components:";
    for (int k = 0; k < N_SHEAR; ++k) {
        const MeanError e = over_blocks(blocks, [k](const TransportBlock& b) { return b.eta_component[k]; });
        file << ' ' << e.mean << " +- " << e.error << (k + 1 < N_SHEAR ? "," : "\n");
    }
}


void write_energy_match_header(std::ostream& os, const Params& p, const EnergyStats& stats) {
    const double unit = 1.0 / (p.N * epsilon_internal(p));
    os << std::setprecision(8) << "# energy matching: E = K + U, NVT average over " << p.energy_avg_steps << " steps\n"
       << "# <E>/N = " << stats.mean * unit << " eps, SD = " << stats.sd * unit << ", error of mean = "
       << stats.error * unit << "; accept if |E - <E>| <= " << p.energy_tol << " SD\n"
       << "#      step   time[ps]    E/N[eps]  (E-<E>)/SD  accepted\n";
}

void write_energy_match_line(std::ostream& os, const System& sys, double E, const EnergyStats& stats,
                             double epsilon, bool accepted) {
    char line[128];
    std::snprintf(line, sizeof(line), "%11ld %10.4f %11.6f %11.4f %9d\n", sys.step, sys.time, E / (sys.N * epsilon),
                  (E - stats.mean) / stats.sd, accepted ? 1 : 0);
    os << line;
}
