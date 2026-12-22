// header file for correlation.cpp

// time correlation functions: velocity autocorrelation function (VACF) and mean-square displacement
// (MSD) for the diffusion constant, shear-stress autocorrelation functions for the viscosity.
// Calculations only: the NVT/NVE loops live in transport.h, writing files in output.h.

#pragma once
#include <array>
#include <deque>
#include <vector>
#include "observables.h"
#include "system.h"
#include "vec3.h"


// ---------------------------------------------------------------- unwrapped positions

// Continuous particle paths, rebuilt from the wrapped positions in System (which is not modified):
//   u_i(new) = u_i(old) + minimum_image(r_i(new) - r_i(old))
// Exact as long as no particle moves more than L/2 per component between two updates.
struct Unwrapper {
    std::vector<Vec3> positions;    // unwrapped positions u_i, A

    explicit Unwrapper(const System& sys);   // u_i = r_i
    void update(const System& sys);

  private:
    std::vector<Vec3> previous;     // wrapped positions at the last update
};


// ---------------------------------------------------------------- correlation functions

// One independent estimate of the correlation functions, lag index n = 0 ... n_lags
struct CorrelationCurve {
    std::vector<double> vacf;       // (1/N) sum_i <v_i(0) . v_i(t_n)>,       A^2 / ps^2
    std::vector<double> msd;        // (1/N) sum_i <|u_i(t_n) - u_i(0)|^2>,   A^2
    std::array<std::vector<double>, N_SHEAR> stress;   // <P_k(0) P_k(t_n)>, each shear component k
                                                       // on its own, [amu / (A ps^2)]^2
    std::vector<long> count;        // time origins averaged at each lag
};

// Accumulates eqn. (13.4.3) on the fly while a trajectory runs:
//   C(n) = 1/(number of origins) sum_m a(x_m) b(x_{m+n})
// Origins are taken every origin_every samples (0 = only the first sample: the direct method,
// eqn. (13.4.1)). The trajectory of n_samples samples (after the one at t = 0) is cut into
// n_blocks equal pieces, and each origin counts towards the piece it starts in.
class CorrelationAccumulator {
  public:
    CorrelationAccumulator(int n_lags, long origin_every, long n_samples, int n_blocks);

    void add(const std::vector<Vec3>& unwrapped, const std::vector<Vec3>& velocities,
             const ShearComponents& shear);
    std::vector<CorrelationCurve> curves() const;    // one normalized curve per block

  private:
    struct Origin {
        long sample;
        int block;
        std::vector<Vec3> r, v;
        ShearComponents shear;
    };
    int n_lags;
    long origin_every, n_samples;
    long sample = 0;                      // index of the next sample
    std::deque<Origin> origins;           // origins still within n_lags of the current sample
    std::vector<CorrelationCurve> sums;   // not yet divided by count
};


// ---------------------------------------------------------------- diffusion constant

// (1/3) int_0^{t_n} C(t) dt for every n (trapezoidal rule), eqn. (13.3.35)
std::vector<double> green_kubo_integral(const std::vector<double>& vacf, double dt);

// (1/6) x least-squares slope of the MSD over t_start <= t <= t_end, eqn. (13.3.36)
double einstein_diffusion(const std::vector<double>& msd, double dt, double t_start, double t_end);


// ---------------------------------------------------------------- shear viscosity

// average of the six shear autocorrelation functions at every lag
std::vector<double> mean_stress_acf(const CorrelationCurve& curve);

// eta(t_n) = V / (kB T) int_0^{t_n} C(t) dt in mPa s, for every n (trapezoidal rule).
// With C = mean_stress_acf this is eqn. (13.3.18); with one component, eqn. (13.3.16).
std::vector<double> viscosity_integral(const std::vector<double>& acf, double dt, double V, double T);


// ---------------------------------------------------------------- error bars

struct MeanError {
    double mean = 0.0;
    double error = 0.0;             // s / sqrt(n), s = sample standard deviation; NaN if n < 2
};

// mean and standard error of independent estimates (one value per snapshot or block)
MeanError mean_and_error(const std::vector<double>& x);
