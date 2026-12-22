// Validation of the NVT/NVE driver: methods, energy matching, NVT isolation and parameter checks.
// Uses N = 108 and short runs. Writes test_transport_*.dat in the current directory and removes them.
// Build: g++ -std=c++17 -O2 -Wall -Wextra -o bin/test_transport test/test_transport.cpp src/transport.cpp src/correlation.cpp src/output.cpp src/observables.cpp src/integrator.cpp src/thermostat.cpp src/force.cpp src/system.cpp src/params.cpp src/init.cpp
// Run:   ./bin/test_transport [seed]

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include "../include/integrator.h"
#include "../include/observables.h"
#include "../include/transport.h"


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

static Params small_params(const std::string& method, unsigned seed) {
    Params p;
    p.mode = "transport";
    p.method = method;
    p.output_prefix = "test_transport_";
    p.seed = seed;
    p.N = 108;
    p.n_equil = 1000;
    p.n_snapshots = (method == "single") ? 1 : 3;
    p.snapshot_every = 100;
    p.corr_steps = 200;
    p.nve_steps = (method == "direct") ? 200 : (method == "single") ? 2000 : 600;
    p.origin_every = 20;
    p.fit_start = 0.5;
    p.fit_end = 1.0;
    p.visc_cutoff = 0.6;
    p.energy_avg_steps = 2000;
    p.energy_check_every = 10;
    return p;
}

static std::string slurp(const std::string& path) {
    std::ifstream f(path);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

static void clean_up() {
    for (const char* f : {"thermo_equil", "thermo_nvt", "corr_blocks", "vacf", "msd", "diffusion", "viscosity",
                          "viscosity_blocks", "energy_match"})
        std::remove((std::string("test_transport_") + f + ".dat").c_str());
}


int main(int argc, char* argv[]) {
    const unsigned seed = (argc > 1) ? static_cast<unsigned>(std::stoul(argv[1])) : 42u;

    std::cout << "\n=== NVE branch ===\n";
    {
        const Params p = small_params("combined", seed);
        std::mt19937_64 rng(p.seed);
        System sys = make_system(p, rng);
        const LennardJones lj(p);
        NoseHooverChain nhc(p, sys.n_dof);
        compute_forces(sys, lj);
        for (int s = 0; s < 1000; ++s) integrate_step(sys, lj, nhc, p.dt);

        const System before = sys;
        const TransportBlock b = run_nve(sys, lj, p, 0).at(0);
        bool same = sys.step == before.step && sys.potential_energy == before.potential_energy;
        for (int i = 0; i < p.N; ++i)
            same = same && magnitude(sys.positions[i] - before.positions[i]) == 0.0 &&
                   magnitude(sys.velocities[i] - before.velocities[i]) == 0.0 &&
                   magnitude(sys.forces[i] - before.forces[i]) == 0.0;
        check(same, "the NVT system is bit-for-bit untouched by an NVE run");
        check(b.drift < 1e-3, "NVE run conserves K + U (largest relative deviation " + std::to_string(b.drift) + ")");
        check(b.curve.msd[0] == 0.0, "MSD(0) = 0");

        // direct: C(0) is |v|^2 of the snapshot itself
        const TransportBlock d = run_nve(sys, lj, small_params("direct", seed), 0).at(0);
        const double v2 = 2.0 * kinetic_energy(sys.velocities, sys.mass) / (sys.mass * sys.N);
        check(std::abs(d.curve.vacf[0] - v2) < 1e-10 * v2, "VACF(0) = <v^2> of the snapshot (= 3 kB T_kin (N-1)/(N m))");
        check(d.curve.count.front() == 1 && d.curve.count.back() == 1, "direct method uses exactly one time origin");
    }

    std::cout << "\n=== The three methods ===\n";
    {
        const std::vector<TransportBlock> direct = run_transport(small_params("direct", seed));
        const std::string nvt_direct = slurp("test_transport_thermo_nvt.dat");
        check(direct.size() == 3, "direct: one estimate per snapshot");

        Params p = small_params("combined", seed);
        const std::vector<TransportBlock> combined = run_transport(p);
        check(combined.size() == 3 && combined[0].curve.count[0] == p.nve_steps / p.origin_every,
              "combined: one estimate per snapshot, many origins in each");
        check(!nvt_direct.empty() && nvt_direct == slurp("test_transport_thermo_nvt.dat"),
              "NVT run is identical whatever the NVE runs do (same thermo_nvt.dat)");

        p.nve_steps = p.corr_steps;
        p.origin_every = static_cast<int>(p.corr_steps);
        const std::vector<TransportBlock> one = run_transport(p);
        bool same = one.size() == direct.size();
        for (std::size_t k = 0; same && k < one.size(); ++k)
            same = one[k].curve.vacf == direct[k].curve.vacf && one[k].curve.msd == direct[k].curve.msd;
        check(same, "combined with one origin per snapshot = direct, exactly");

        p = small_params("single", seed);
        const std::vector<TransportBlock> single = run_transport(p);
        check(single.size() == static_cast<std::size_t>(p.n_blocks) && single.back().snapshot == 0,
              "single: n_blocks estimates from one NVE run");
    }

    std::cout << "\n=== Energy matching ===\n";
    {
        std::vector<double> E;
        for (int k = 0; k < 1000; ++k) E.push_back(k % 2 == 0 ? -10.0 : -6.0);
        const EnergyStats s = energy_stats(E);
        check(std::abs(s.mean + 8.0) < 1e-12 && std::abs(s.sd - 2.0) < 1e-12, "mean and SD of a known series");
        check(energy_matches(-6.1, s, 1.0) && energy_matches(-9.9, s, 1.0) && !energy_matches(-5.9, s, 1.0) &&
                  !energy_matches(-10.1, s, 1.0), "accepts within energy_tol SD on both sides, rejects outside");

        Params p = small_params("single", seed);
        p.energy_tol = 0.1;
        run_transport(p);
        std::istringstream log(slurp("test_transport_energy_match.dat"));
        std::string line;
        bool consistent = true;
        int accepted = 0;
        while (std::getline(log, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream row(line);
            double step, time, energy, z;
            int ok;
            row >> step >> time >> energy >> z >> ok;
            consistent = consistent && (std::abs(z) <= 0.1 + 1e-4) == (ok == 1) && accepted == 0;
            accepted += ok;
        }
        check(consistent && accepted == 1, "run starts at the first candidate inside the tolerance");

        p.energy_tol = 1e-9;
        p.energy_max_checks = 3;
        check(throws([&] { run_transport(p); }), "stops with an error when no snapshot matches");
    }

    std::cout << "\n=== Parameter checks ===\n";
    {
        auto rejected = [&](const std::string& method, void (*change)(Params&)) {
            Params p = small_params(method, seed);
            change(p);
            return throws([&] { check_params(p); });
        };
        for (const char* m : {"direct", "single", "combined"})
            check(!rejected(m, [](Params&) {}), std::string("valid settings accepted: ") + m);
        check(rejected("combined", [](Params& p) { p.mode = "transprot"; }), "unknown mode");
        check(rejected("combined", [](Params& p) { p.method = "fft"; }), "unknown method");
        check(rejected("combined", [](Params& p) { p.nve_steps = 100; }), "nve_steps < corr_steps");
        check(rejected("combined", [](Params& p) { p.fit_end = 1.5; }), "fit window beyond corr_steps");
        check(rejected("combined", [](Params& p) { p.origin_every = 21; }), "origin_every not a multiple of corr_every");
        check(rejected("combined", [](Params& p) { p.output_prefix = ""; }), "missing output_prefix");
        check(rejected("combined", [](Params& p) { p.thermostat = "none"; }), "thermostat none");
        check(rejected("direct", [](Params& p) { p.nve_steps = 400; }), "direct with nve_steps != corr_steps");
        check(rejected("single", [](Params& p) { p.n_snapshots = 5; }), "single with several snapshots");
        check(rejected("single", [](Params& p) { p.n_blocks = 11; }), "single with blocks shorter than corr_steps");
        Params old;   // no transport keys: must behave as before
        check(old.mode == "structure" && !throws([&] { check_params(old); }), "default mode is structure");
    }

    clean_up();
    std::cout << "\n" << n_pass << " passed, " << n_fail << " failed\n";
    return n_fail == 0 ? 0 : 1;
}
