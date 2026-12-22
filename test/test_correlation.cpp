// Validation of the unwrapping, the VACF/MSD accumulator, the two diffusion estimates and error bars.
// Everything here has a known answer; no molecular dynamics is run.
// Build: g++ -std=c++17 -O2 -Wall -Wextra -o bin/test_correlation test/test_correlation.cpp src/correlation.cpp src/system.cpp src/params.cpp src/init.cpp src/observables.cpp
// Run:   ./bin/test_correlation [seed]

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <random>
#include <string>
#include <vector>
#include "../include/correlation.h"


// ---------------------------------------------------------------- tiny test harness
static int n_pass = 0, n_fail = 0;

static void check(bool ok, const std::string& what) {
    std::cout << (ok ? "  [PASS] " : "  [FAIL] ") << what << "\n";
    (ok ? n_pass : n_fail)++;
}

template <class F>
static void check_throws(F f, const std::string& what) {
    bool threw = false;
    try { f(); } catch (const std::runtime_error&) { threw = true; }
    check(threw, what);
}

static bool close(double a, double b, double tol) { return std::abs(a - b) <= tol; }


int main(int argc, char* argv[]) {
    std::mt19937_64 rng(argc > 1 ? std::stoul(argv[1]) : 42u);
    std::normal_distribution<double> normal;

    std::cout << "\n=== Unwrapping and MSD: constant velocity across the boundaries ===\n";
    {
        System sys;
        sys.N = 2;
        sys.L = 10.0;
        sys.positions = {{9.5, 0.2, 5.0}, {1.0, 9.9, 0.1}};
        sys.velocities = {{3.0, -2.0, 0.5}, {-1.0, 4.0, -2.5}};
        const std::vector<Vec3> start = sys.positions;
        const double dt = 0.01;
        const int n = 5000;                       // 50 ps: up to 20 box lengths
        Unwrapper u(sys);
        CorrelationAccumulator acc(1000, 7, n, 1);
        acc.add(u.positions, sys.velocities, ShearComponents{});
        for (int s = 1; s <= n; ++s) {
            for (int i = 0; i < 2; ++i) sys.positions[i] += dt * sys.velocities[i];
            wrap_positions(sys);
            u.update(sys);
            acc.add(u.positions, sys.velocities, ShearComponents{});
        }
        double err = 0.0;
        for (int i = 0; i < 2; ++i)
            err = std::max(err, magnitude(u.positions[i] - start[i] - (n * dt) * sys.velocities[i]));
        check(err < 1e-9, "unwrapped path = r(0) + v t after ~20 box crossings");

        const double v2 = 0.5 * (magnitude_squared(sys.velocities[0]) + magnitude_squared(sys.velocities[1]));
        const CorrelationCurve c = acc.curves()[0];
        double e_msd = 0.0, e_vacf = 0.0;
        for (int k = 0; k <= 1000; ++k) {
            e_msd = std::max(e_msd, std::abs(c.msd[k] - v2 * k * dt * k * dt));
            e_vacf = std::max(e_vacf, std::abs(c.vacf[k] - v2));
        }
        check(e_msd < 1e-7, "MSD(t) = <v^2> t^2");
        check(e_vacf < 1e-10, "VACF(t) = <v^2>");
    }

    std::cout << "\n=== Accumulator against brute-force eqn. (13.4.3) ===\n";
    {
        const int N = 5, n = 240, lags = 30;
        std::vector<std::vector<Vec3>> r(n + 1, std::vector<Vec3>(N)), v = r;
        for (int s = 0; s <= n; ++s)
            for (int i = 0; i < N; ++i) {
                r[s][i] = {normal(rng), normal(rng), normal(rng)};
                v[s][i] = {normal(rng), normal(rng), normal(rng)};
            }
        std::vector<ShearComponents> P(n + 1);
        for (ShearComponents& x : P)
            for (double& y : x) y = normal(rng);
        for (int every : {0, 1, 7}) {
            for (int blocks : {1, 4}) {
                CorrelationAccumulator acc(lags, every, n, every == 0 ? 1 : blocks);
                for (int s = 0; s <= n; ++s) acc.add(r[s], v[s], P[s]);
                const std::vector<CorrelationCurve> c = acc.curves();
                const int nb = static_cast<int>(c.size()), len = n / nb;
                double err = 0.0;
                bool counts = true;
                for (int b = 0; b < nb; ++b)
                    for (int k = 0; k <= lags; ++k) {
                        double vv = 0.0, rr = 0.0;
                        ShearComponents pp{};
                        long m = 0;
                        for (int s = b * len; s < (b + 1) * len && s + k <= n; ++s) {
                            if (every == 0 ? s != 0 : s % every != 0) continue;
                            for (int i = 0; i < N; ++i) {
                                vv += dot(v[s][i], v[s + k][i]) / N;
                                rr += magnitude_squared(r[s + k][i] - r[s][i]) / N;
                            }
                            for (int a = 0; a < N_SHEAR; ++a) pp[a] += P[s][a] * P[s + k][a];
                            ++m;
                        }
                        err = std::max({err, std::abs(c[b].vacf[k] - vv / m), std::abs(c[b].msd[k] - rr / m)});
                        for (int a = 0; a < N_SHEAR; ++a)
                            err = std::max(err, std::abs(c[b].stress[a][k] - pp[a] / m));
                        counts = counts && c[b].count[k] == m;
                    }
                check(err < 1e-12 && counts, "origin every " + std::to_string(every) + " samples, " +
                                                 std::to_string(nb) + " block(s): curves and origin counts");
            }
        }
        check_throws([] { CorrelationAccumulator(30, 1, 100, 4); }, "blocks shorter than the correlation time rejected");
    }

    std::cout << "\n=== Diffusion constant from known curves ===\n";
    {
        // Langevin particle: C(t) = C0 exp(-g t), MSD = (2 C0/g^2)(g t - 1 + exp(-g t)), D = C0 / (3 g)
        const double C0 = 6.0, g = 4.0, dt = 0.02, D = C0 / (3.0 * g);
        std::vector<double> C, M;
        for (int k = 0; k <= 250; ++k) {
            const double t = k * dt;
            C.push_back(C0 * std::exp(-g * t));
            M.push_back(2.0 * C0 / (g * g) * (g * t - 1.0 + std::exp(-g * t)));
        }
        check(close(green_kubo_integral(C, dt).back(), D, 1e-3 * D), "Green-Kubo: exponential VACF gives C0/(3 g)");
        check(close(einstein_diffusion(M, dt, 2.0, 5.0), D, 1e-3 * D), "Einstein: matching MSD gives the same D");

        std::vector<double> line;
        for (int k = 0; k <= 250; ++k) line.push_back(0.7 + 6.0 * 0.3 * k * dt);
        check(close(einstein_diffusion(line, dt, 2.0, 5.0), 0.3, 1e-12), "straight line with an offset: exact slope / 6");
        line[99] = line[0] = 1e6;    // t = 1.98 ps and 0: just outside the window
        check(close(einstein_diffusion(line, dt, 2.0, 5.0), 0.3, 1e-12), "points outside the fit window are ignored");
        check_throws([&] { einstein_diffusion(line, dt, 6.0, 7.0); }, "empty fit window rejected");
    }

    std::cout << "\n=== Error bars ===\n";
    {
        const MeanError e = mean_and_error({1.0, 2.0, 3.0, 4.0});
        check(close(e.mean, 2.5, 1e-14) && close(e.error, std::sqrt(5.0 / 12.0), 1e-14), "mean and s/sqrt(n) of 1, 2, 3, 4");
        check(std::isnan(mean_and_error({1.0}).error), "one estimate: no error bar (NaN)");
    }

    std::cout << "\n" << n_pass << " passed, " << n_fail << " failed\n";
    return n_fail == 0 ? 0 : 1;
}
