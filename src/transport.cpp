#include "../include/transport.h"
#include "../include/integrator.h"
#include "../include/observables.h"
#include "../include/output.h"
#include "../include/thermostat.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <random>
#include <stdexcept>


// ---------------------------------------------------------------- energy matching

EnergyStats energy_stats(const std::vector<double>& E) {
    const std::size_t n_blocks = 10, len = E.size() / n_blocks;
    if (len < 1) throw std::runtime_error("energy_stats: need at least 10 values");
    RunningAverage all;
    std::vector<double> block_means;
    for (double e : E) all.add(e);
    for (std::size_t b = 0; b < n_blocks; ++b) {
        RunningAverage block;
        for (std::size_t k = b * len; k < (b + 1) * len; ++k) block.add(E[k]);
        block_means.push_back(block.mean());
    }
    return {all.mean(), all.std_dev(), mean_and_error(block_means).error};
}

bool energy_matches(double E, const EnergyStats& stats, double tol) {
    return std::abs(E - stats.mean) <= tol * stats.sd;
}


// ---------------------------------------------------------------- one NVE run

void evaluate_block(TransportBlock& block, const Params& p) {
    const double dt_corr = p.corr_every * p.dt;
    const double V = std::pow(box_length(p), 3);
    const std::size_t n_cut = static_cast<std::size_t>(std::lround(p.visc_cutoff / dt_corr));

    block.D_vacf = green_kubo_integral(block.curve.vacf, dt_corr).back();
    block.D_msd = einstein_diffusion(block.curve.msd, dt_corr, p.fit_start, p.fit_end);
    block.eta = viscosity_integral(mean_stress_acf(block.curve), dt_corr, V, p.T).at(n_cut);
    for (int k = 0; k < N_SHEAR; ++k)
        block.eta_component[k] = viscosity_integral(block.curve.stress[k], dt_corr, V, p.T).at(n_cut);
}


std::vector<TransportBlock> run_nve(System sys, const LennardJones& lj, const Params& p, int snapshot) {
    const int n_blocks = (p.method == "single") ? p.n_blocks : 1;
    const long origin_every = (p.method == "direct") ? 0 : p.origin_every / p.corr_every;

    CorrelationAccumulator acc(static_cast<int>(p.corr_steps / p.corr_every), origin_every,
                               p.nve_steps / p.corr_every, n_blocks);
    Unwrapper unwrapped(sys);

    const double E0 = conserved_energy(sys);        // K + U
    const double t_snapshot = sys.time;
    std::vector<RunningAverage> T(n_blocks);
    std::vector<double> drift(n_blocks, 0.0);

    acc.add(unwrapped.positions, sys.velocities, shear_components(pressure_tensor(sys)));   // t = 0
    for (long s = 1; s <= p.nve_steps; ++s) {
        integrate_step(sys, lj, p.dt);              // plain velocity Verlet
        const long b = (s - 1) * n_blocks / p.nve_steps;
        T[b].add(temperature(sys.velocities, sys.mass));
        drift[b] = std::max(drift[b], std::abs((conserved_energy(sys) - E0) / E0));
        if (s % p.corr_every == 0) {
            unwrapped.update(sys);
            acc.add(unwrapped.positions, sys.velocities, shear_components(pressure_tensor(sys)));
        }
    }

    std::vector<TransportBlock> blocks;
    const std::vector<CorrelationCurve> curves = acc.curves();
    for (int b = 0; b < n_blocks; ++b) {
        TransportBlock r;
        r.snapshot = snapshot;
        r.t_snapshot = t_snapshot;
        r.E = E0;
        r.T_mean = T[b].mean();
        r.drift = drift[b];
        r.curve = curves[b];
        evaluate_block(r, p);
        blocks.push_back(r);
    }
    return blocks;
}


// ---------------------------------------------------------------- results

// all result files and the summary on screen; shared by run_transport and combine_runs
static void report(const Params& p, const std::vector<TransportBlock>& blocks, const std::vector<unsigned>& seeds) {
    write_correlation_blocks(output_path(p, "corr_blocks.dat"), p, blocks, seeds);
    write_vacf(output_path(p, "vacf.dat"), p, blocks);
    write_msd(output_path(p, "msd.dat"), p, blocks);
    write_diffusion(output_path(p, "diffusion.dat"), p, blocks);
    write_viscosity(output_path(p, "viscosity.dat"), p, blocks);
    write_viscosity_blocks(output_path(p, "viscosity_blocks.dat"), p, blocks);

    std::vector<double> D_vacf, D_msd, eta, T;
    double max_drift = 0.0;
    for (const TransportBlock& b : blocks) {
        D_vacf.push_back(b.D_vacf);
        D_msd.push_back(b.D_msd);
        eta.push_back(b.eta);
        T.push_back(b.T_mean);
        max_drift = std::max(max_drift, b.drift);
    }
    const MeanError gk = mean_and_error(D_vacf), ein = mean_and_error(D_msd), visc = mean_and_error(eta),
                    T_nve = mean_and_error(T);
    std::printf("# ---- summary (%s, %zu independent estimates)\n", p.method.c_str(), blocks.size());
    std::printf("#   D (VACF) = %.5f +- %.5f A^2/ps\n", gk.mean, gk.error);
    std::printf("#   D (MSD)  = %.5f +- %.5f A^2/ps      (1 A^2/ps = 1e-4 cm^2/s)\n", ein.mean, ein.error);
    std::printf("#   eta      = %.5f +- %.5f mPa s       (integral to %.2f ps)\n", visc.mean, visc.error, p.visc_cutoff);
    std::printf("#   NVE <T_kin> = %.3f +- %.3f K (target %.1f K), largest NVE energy deviation %.1e\n",
                T_nve.mean, T_nve.error, p.T, max_drift);
}


std::vector<TransportBlock> combine_runs(const Params& p, const std::vector<std::string>& prefixes) {
    if (prefixes.empty()) throw std::runtime_error("combine_runs: no runs given");
    std::vector<TransportBlock> all;
    std::vector<unsigned> seeds;
    for (const std::string& prefix : prefixes) {
        if (prefix == p.output_prefix)
            throw std::runtime_error("combine_runs: output prefix '" + prefix + "' would overwrite an input");
        std::vector<unsigned> new_seeds;
        for (TransportBlock& b : read_correlation_blocks(prefix + "corr_blocks.dat", p, new_seeds)) {
            evaluate_block(b, p);
            all.push_back(b);
        }
        for (unsigned seed : new_seeds) {
            if (std::find(seeds.begin(), seeds.end(), seed) != seeds.end())
                throw std::runtime_error("combine_runs: seed " + std::to_string(seed) +
                                         " appears twice (the same run would be counted twice)");
            seeds.push_back(seed);
        }
    }
    report(p, all, seeds);
    return all;
}


// ---------------------------------------------------------------- NVT run with NVE branches

std::vector<TransportBlock> run_transport(const Params& p) {
    const auto t_start = std::chrono::steady_clock::now();
    const double eps = epsilon_internal(p);

    std::mt19937_64 rng(p.seed);
    System sys = make_system(p, rng);
    const LennardJones lj(p);
    NoseHooverChain nhc(p, sys.n_dof);
    compute_forces(sys, lj);

    EnergyDrift drift;                              // of H', over the whole NVT run
    RunningAverage T_equil, T_nvt;
    std::ofstream thermo_equil = open_output(output_path(p, "thermo_equil.dat"));
    std::ofstream thermo_nvt = open_output(output_path(p, "thermo_nvt.dat"));
    drift.start(conserved_energy(sys, nhc));
    write_thermo_header(thermo_equil, p, "equilibration", drift.E0);
    write_thermo_line(thermo_equil, sys, drift.E0, drift, T_equil, eps);
    write_thermo_header(thermo_nvt, p, "NVT sampling", drift.E0);

    auto advance_nvt = [&](long n_steps, RunningAverage& T_avg, std::ofstream& thermo,
                           const std::function<void()>& after_step) {
        for (long s = 0; s < n_steps; ++s) {
            integrate_step(sys, lj, nhc, p.dt);
            const double H = conserved_energy(sys, nhc);
            drift.add(H);
            T_avg.add(temperature(sys.velocities, sys.mass));
            if (sys.step % p.thermo_every == 0) write_thermo_line(thermo, sys, H, drift, T_avg, eps);
            if (after_step) after_step();
        }
    };

    // ---- equilibration
    std::printf("# ---- run\n");
    advance_nvt(p.n_equil, T_equil, thermo_equil, nullptr);
    std::printf("  equilibration: %ld steps, <T_kin> = %.3f K\n", p.n_equil, T_equil.mean());

    // ---- energy matching (single method): stay in NVT until K + U is typical of the ensemble
    if (p.method == "single" && p.energy_match) {
        std::vector<double> E;
        advance_nvt(p.energy_avg_steps, T_nvt, thermo_nvt, [&]() { E.push_back(conserved_energy(sys)); });
        const EnergyStats stats = energy_stats(E);
        const double unit = 1.0 / (p.N * eps);
        std::printf("  NVT energy over %ld steps: <K+U>/N = %.5f eps, SD %.5f, error of mean %.5f (%.2f SD)\n",
                    p.energy_avg_steps, stats.mean * unit, stats.sd * unit, stats.error * unit,
                    stats.error / stats.sd);
        if (stats.error > 0.25 * stats.sd)
            std::printf("  WARNING: the mean energy is not converged; increase energy_avg_steps\n");

        std::ofstream log = open_output(output_path(p, "energy_match.dat"));
        write_energy_match_header(log, p, stats);
        bool found = false;
        for (long k = 1; k <= p.energy_max_checks && !found; ++k) {
            advance_nvt(p.energy_check_every, T_nvt, thermo_nvt, nullptr);
            const double E_now = conserved_energy(sys);
            found = energy_matches(E_now, stats, p.energy_tol);
            write_energy_match_line(log, sys, E_now, stats, eps, found);
            if (found)
                std::printf("  snapshot accepted at check %ld: K+U is %+.3f SD from the mean (tolerance %.3f SD)\n",
                            k, (E_now - stats.mean) / stats.sd, p.energy_tol);
        }
        if (!found)
            throw std::runtime_error("no snapshot within energy_tol after energy_max_checks checks");
    }

    // ---- NVE branches; the NVT run continues between them
    std::vector<TransportBlock> blocks;
    for (int k = 0; k < p.n_snapshots; ++k) {
        if (k > 0) advance_nvt(p.snapshot_every, T_nvt, thermo_nvt, nullptr);
        for (const TransportBlock& b : run_nve(sys, lj, p, k)) blocks.push_back(b);
        if ((k + 1) % std::max(1, p.n_snapshots / 10) == 0)
            std::printf("  NVE run %d of %d done\n", k + 1, p.n_snapshots);
        std::fflush(stdout);
    }

    // ---- results
    report(p, blocks, {p.seed});
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::printf("#   Delta E of H' over the NVT run (%ld steps): %.3e\n", drift.n, drift.delta_E());
    std::printf("#   run time %.1f s\n", seconds);
    return blocks;
}
