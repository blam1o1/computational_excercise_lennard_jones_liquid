// Validation of the shear viscosity: virial and pressure tensors, Green-Kubo integral, combining runs.
// Writes test_visc_*.dat in the current directory and removes them.
// Build: g++ -std=c++17 -O2 -Wall -Wextra -o bin/test_viscosity test/test_viscosity.cpp src/transport.cpp src/correlation.cpp src/output.cpp src/observables.cpp src/integrator.cpp src/thermostat.cpp src/force.cpp src/system.cpp src/params.cpp src/init.cpp
// Run:   ./bin/test_viscosity [seed]

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "../include/integrator.h"
#include "../include/observables.h"
#include "../include/transport.h"
#include "../include/units.h"


// ---------------------------------------------------------------- tiny test harness
static int n_pass = 0, n_fail = 0;

static void check(bool ok, const std::string& what) {
    std::cout << (ok ? "  [PASS] " : "  [FAIL] ") << what << "\n";
    (ok ? n_pass : n_fail)++;
}

template <class F>
static bool throws(F f) {
    try { f(); } catch (const std::runtime_error&) { return true; }
    return false;
}

// ---------------------------------------------------------------- helpers

static double largest(const SymTensor& t) {
    return std::max({std::abs(t.xx), std::abs(t.yy), std::abs(t.zz), std::abs(t.xy), std::abs(t.xz), std::abs(t.yz)});
}

static SymTensor minus(const SymTensor& a, const SymTensor& b) {
    return {a.xx - b.xx, a.yy - b.yy, a.zz - b.zz, a.xy - b.xy, a.xz - b.xz, a.yz - b.yz};
}

// short N = 108 transport run
static Params small_params(const std::string& method, const std::string& prefix, unsigned seed) {
    Params p;
    p.mode = "transport";
    p.method = method;
    p.output_prefix = prefix;
    p.seed = seed;
    p.N = 108;
    p.n_equil = 500;
    p.n_snapshots = (method == "single") ? 1 : 3;
    p.snapshot_every = 100;
    p.corr_steps = 200;
    p.nve_steps = (method == "direct") ? 200 : (method == "single") ? 2000 : 600;
    p.origin_every = 20;
    p.fit_start = 0.5;
    p.fit_end = 1.0;
    p.visc_cutoff = 0.6;
    p.energy_avg_steps = 1000;
    p.energy_check_every = 10;
    return p;
}

static void clean_up() {
    for (const char* run : {"a_", "b_", "all_", "s_", "s2_"})
        for (const char* f : {"thermo_equil", "thermo_nvt", "corr_blocks", "vacf", "msd", "diffusion", "viscosity",
                              "viscosity_blocks", "energy_match"})
            std::remove((std::string("test_visc_") + run + f + ".dat").c_str());
}

static bool same_results(const TransportBlock& a, const TransportBlock& b, double tol) {
    bool ok = a.snapshot == b.snapshot && std::abs(a.T_mean - b.T_mean) < tol && std::abs(a.D_vacf - b.D_vacf) < tol &&
              std::abs(a.D_msd - b.D_msd) < tol && std::abs(a.eta - b.eta) < tol && a.curve.count == b.curve.count;
    for (int k = 0; k < N_SHEAR; ++k) ok = ok && std::abs(a.eta_component[k] - b.eta_component[k]) < tol;
    return ok;
}


int main(int argc, char* argv[]) {
    const unsigned seed = (argc > 1) ? static_cast<unsigned>(std::stoul(argv[1])) : 42u;
    std::mt19937_64 rng(seed);

    // a thermalized N = 108 liquid
    const Params p = small_params("combined", "test_visc_a_", seed);
    const LennardJones lj(p);
    System liquid = make_system(p, rng);
    NoseHooverChain nhc(p, liquid.n_dof);
    compute_forces(liquid, lj);
    for (int s = 0; s < 1000; ++s) integrate_step(liquid, lj, nhc, p.dt);

    std::cout << "\n=== Virial tensor ===\n";
    {
        const SymTensor W = liquid.virial_tensor;
        check(std::abs(W.trace() - liquid.virial) < 1e-10 * largest(W), "liquid: trace = scalar virial");

        // same tensor from the independent pair_dudr, with both off-diagonal orders
        SymTensor ref;
        double yx = 0.0;
        for (int i = 0; i < p.N; ++i)
            for (int j = i + 1; j < p.N; ++j) {
                const Vec3 d = minimum_image(liquid.positions[i] - liquid.positions[j], liquid.L);
                const Vec3 f = (-lj.pair_dudr(magnitude(d)) / magnitude(d)) * d;
                ref.xx += f.x * d.x; ref.yy += f.y * d.y; ref.zz += f.z * d.z;
                ref.xy += f.x * d.y; ref.xz += f.x * d.z; ref.yz += f.y * d.z;
                yx += f.y * d.x;
            }
        check(largest(minus(W, ref)) < 1e-9 * largest(W), "liquid: equals an independent sum of -u'(r) r_a r_b / r");
        check(std::abs(W.xy - yx) < 1e-9 * largest(W), "liquid: symmetric (W_xy = W_yx)");

        // moving everything through the periodic boundary changes nothing
        System shifted = liquid;
        for (Vec3& r : shifted.positions) r += Vec3{0.37 * liquid.L, 0.61 * liquid.L, 0.83 * liquid.L};
        wrap_positions(shifted);
        compute_forces(shifted, lj);
        check(largest(minus(W, shifted.virial_tensor)) < 1e-8 * largest(W), "liquid: unchanged by a shift across the boundaries");

        // definition: W_ab = -dU/d(strain_ab) for a cluster far from the boundaries, r_a -> r_a + h r_b.
        // One pair sits inside the switching shell, so a missing u S' term would show up.
        System c = liquid;
        const double L = c.L, s = lj.sigma, shell = lj.rc - 0.5 * lj.lambda;
        const Vec3 o{0.5 * L, 0.5 * L, 0.5 * L}, n = Vec3{1.0, 2.0, 2.0} / 3.0;
        c.positions = {o, o + shell * n, o + s * Vec3{0.8, -0.7, 0.2}, o + s * Vec3{-0.3, 0.6, 0.9}};
        c.velocities.assign(4, Vec3{});
        c.N = 4;
        compute_forces(c, lj);
        auto U_strained = [&](int a, int b, double h) {
            System t = c;
            for (Vec3& r : t.positions) {
                const Vec3 d = r - o;
                const double from[3] = {d.x, d.y, d.z};
                double* to[3] = {&r.x, &r.y, &r.z};
                *to[a] += h * from[b];
            }
            compute_forces(t, lj);
            return t.potential_energy;
        };
        const double h = 1e-6;
        auto fd = [&](int a, int b) { return -(U_strained(a, b, h) - U_strained(a, b, -h)) / (2.0 * h); };
        const SymTensor num{fd(0, 0), fd(1, 1), fd(2, 2), fd(0, 1), fd(0, 2), fd(1, 2)};
        check(largest(minus(c.virial_tensor, num)) < 1e-6 * largest(num), "cluster: W_ab = -dU/d(strain_ab), all six components");
    }

    std::cout << "\n=== Pressure tensor and shear components ===\n";
    {
        const double V = std::pow(liquid.L, 3);
        const SymTensor P = pressure_tensor(liquid);
        const double twoK = 2.0 * kinetic_energy(liquid.velocities, liquid.mass);
        check(std::abs(P.trace() * V - (twoK + liquid.virial)) < 1e-10 * twoK, "trace(P) V = 2 K + W");

        // two particles, no virial: P_ab = m sum v_a v_b / V by hand
        System gas;
        gas.N = 2; gas.mass = 2.0; gas.L = 2.0;
        gas.velocities = {{1.0, 2.0, 3.0}, {-1.0, 0.0, 4.0}};
        const SymTensor K = pressure_tensor(gas);
        check(largest(minus(K, {0.5, 1.0, 6.25, 0.5, -0.25, 1.5})) < 1e-14, "kinetic part of two particles, by hand");

        const ShearComponents c = shear_components({1.0, 4.0, 10.0, 0.1, 0.2, 0.3});
        const ShearComponents want = {0.1, 0.2, 0.3, -1.5, -3.0, -4.5};
        double err = 0.0;
        for (int k = 0; k < N_SHEAR; ++k) err = std::max(err, std::abs(c[k] - want[k]));
        check(err < 1e-14, "six shear components and their order");

        // rotating by 45 degrees about z turns P_xy into (P_xx - P_yy)/2: why the factor 1/2 is right
        System turned = gas;
        const double q = std::sqrt(0.5);
        for (Vec3& v : turned.velocities) v = Vec3{q * (v.x + v.y), q * (v.y - v.x), v.z};
        check(std::abs(shear_components(pressure_tensor(turned))[3] - K.xy) < 1e-14, "(P_xx - P_yy)/2 = P_xy seen from axes at 45 degrees");
    }

    std::cout << "\n=== Green-Kubo integral ===\n";
    {
        // C(t) = C0 exp(-t/tau): eta = V C0 tau / (kB T). Chosen so that eta = 1 mPa s in SI.
        const double V = 43200.0, T = 100.0, tau = 0.25, dt = 0.02;
        const double kT_SI = 1.380649e-23 * T, V_SI = V * 1e-30, tau_SI = tau * 1e-12;
        const double C0_SI = 1e-3 * kT_SI / (V_SI * tau_SI);                        // Pa^2
        const double pressure_unit = 1.66053906660e-27 / (1e-10 * 1e-24);           // amu/(A ps^2) in Pa
        std::vector<double> C;
        for (int k = 0; k <= 250; ++k) C.push_back(C0_SI / (pressure_unit * pressure_unit) * std::exp(-k * dt / tau));
        const std::vector<double> eta = viscosity_integral(C, dt, V, T);
        check(eta[0] == 0.0 && std::abs(eta.back() - 1.0) < 1e-3, "exponential decay: 1 mPa s, checked through SI units");

        CorrelationCurve curve;
        for (int k = 0; k < N_SHEAR; ++k) curve.stress[k] = {1.0 * k, 2.0 * k};
        const std::vector<double> m = mean_stress_acf(curve);
        check(std::abs(m[0] - 2.5) < 1e-14 && std::abs(m[1] - 5.0) < 1e-14, "average over the six components");
    }

    std::cout << "\n=== Runs and combining them ===\n";
    {
        const std::vector<TransportBlock> a = run_transport(small_params("direct", "test_visc_a_", seed));
        const std::vector<TransportBlock> b = run_transport(small_params("direct", "test_visc_b_", seed + 1000));

        double err = 0.0;
        for (const TransportBlock& x : a) {
            double mean = 0.0;
            for (double e : x.eta_component) mean += e / N_SHEAR;
            err = std::max(err, std::abs(mean - x.eta));
        }
        check(err < 1e-12, "eta = mean of the six separately integrated components");

        const Params all = small_params("direct", "test_visc_all_", 0);
        const std::vector<TransportBlock> ab = combine_runs(all, {"test_visc_a_", "test_visc_b_"});
        bool same = ab.size() == a.size() + b.size();
        for (std::size_t k = 0; same && k < ab.size(); ++k)
            same = same_results(ab[k], k < a.size() ? a[k] : b[k - a.size()], 1e-6);
        check(same, "two direct jobs combined = the blocks of both, D and eta unchanged");

        const std::vector<TransportBlock> s = run_transport(small_params("single", "test_visc_s_", seed));
        const std::vector<TransportBlock> s2 = combine_runs(small_params("single", "test_visc_s2_", 0), {"test_visc_s_"});
        same = s.size() == s2.size();
        for (std::size_t k = 0; same && k < s.size(); ++k) same = same_results(s[k], s2[k], 1e-6);
        check(same, "one single-method job survives writing and reading");

        check(throws([&] { combine_runs(all, {"test_visc_a_", "test_visc_a_"}); }), "same seed twice rejected");
        check(throws([&] { combine_runs(all, {"test_visc_a_", "test_visc_s_"}); }), "different methods rejected");
        Params hot = all;
        hot.T = 101.0;
        check(throws([&] { combine_runs(hot, {"test_visc_a_"}); }), "different temperature rejected");
        check(throws([&] { combine_runs(all, {"test_visc_missing_"}); }), "missing run rejected");
        check(throws([&] { combine_runs(small_params("direct", "test_visc_a_", 0), {"test_visc_a_"}); }), "output onto an input rejected");
        Params bad = all;
        bad.visc_cutoff = 1.5;
        check(throws([&] { check_params(bad); }), "visc_cutoff beyond corr_steps rejected");
    }

    clean_up();
    std::cout << "\n" << n_pass << " passed, " << n_fail << " failed\n";
    return n_fail == 0 ? 0 : 1;
}
