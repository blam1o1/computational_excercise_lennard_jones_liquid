#include "../include/correlation.h"
#include "../include/units.h"
#include <cmath>
#include <limits>
#include <stdexcept>


// ---------------------------------------------------------------- unwrapped positions

Unwrapper::Unwrapper(const System& sys) : positions(sys.positions), previous(sys.positions) {}

void Unwrapper::update(const System& sys) {
    for (std::size_t i = 0; i < positions.size(); ++i)
        positions[i] += minimum_image(sys.positions[i] - previous[i], sys.L);
    previous = sys.positions;
}


// ---------------------------------------------------------------- correlation functions

CorrelationAccumulator::CorrelationAccumulator(int n_lags_, long origin_every_, long n_samples_, int n_blocks)
    : n_lags(n_lags_), origin_every(origin_every_), n_samples(n_samples_) {
    if (n_lags < 1 || origin_every < 0 || n_blocks < 1)
        throw std::runtime_error("CorrelationAccumulator: need n_lags >= 1, origin_every >= 0, n_blocks >= 1");
    if (n_samples / n_blocks < n_lags)
        throw std::runtime_error("CorrelationAccumulator: each block must be at least n_lags samples long");
    CorrelationCurve zero;
    zero.vacf.assign(n_lags + 1, 0.0);
    zero.msd.assign(n_lags + 1, 0.0);
    for (std::vector<double>& s : zero.stress) s.assign(n_lags + 1, 0.0);
    zero.count.assign(n_lags + 1, 0);
    sums.assign(n_blocks, zero);
}


void CorrelationAccumulator::add(const std::vector<Vec3>& unwrapped, const std::vector<Vec3>& velocities,
                                 const ShearComponents& shear) {
    if (sample > n_samples) throw std::runtime_error("CorrelationAccumulator::add: more samples than announced");

    // drop the origin that is now too old
    if (!origins.empty() && sample - origins.front().sample > n_lags) origins.pop_front();

    // new origin? (the very last sample could only contribute to lag 0, so it is not used)
    const bool is_origin = (origin_every == 0) ? sample == 0 : sample % origin_every == 0 && sample < n_samples;
    if (is_origin) {
        const int block = static_cast<int>(sample * static_cast<long>(sums.size()) / n_samples);
        origins.push_back({sample, block, unwrapped, velocities, shear});
    }

    // correlate the current sample with every live origin
    const std::size_t N = velocities.size();
    for (const Origin& o : origins) {
        double vv = 0.0, dr2 = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            vv += dot(o.v[i], velocities[i]);
            dr2 += magnitude_squared(unwrapped[i] - o.r[i]);
        }
        const long lag = sample - o.sample;
        CorrelationCurve& s = sums[o.block];
        s.vacf[lag] += vv / N;
        s.msd[lag] += dr2 / N;
        for (int k = 0; k < N_SHEAR; ++k) s.stress[k][lag] += o.shear[k] * shear[k];
        ++s.count[lag];
    }
    ++sample;
}


std::vector<CorrelationCurve> CorrelationAccumulator::curves() const {
    std::vector<CorrelationCurve> result = sums;
    for (CorrelationCurve& c : result) {
        for (int n = 0; n <= n_lags; ++n) {
            if (c.count[n] == 0) throw std::runtime_error("CorrelationAccumulator: a lag has no samples");
            c.vacf[n] /= c.count[n];
            c.msd[n] /= c.count[n];
            for (std::vector<double>& s : c.stress) s[n] /= c.count[n];
        }
    }
    return result;
}


// ---------------------------------------------------------------- diffusion constant

std::vector<double> green_kubo_integral(const std::vector<double>& vacf, double dt) {
    std::vector<double> D(vacf.size(), 0.0);
    for (std::size_t n = 1; n < vacf.size(); ++n) D[n] = D[n - 1] + 0.5 * dt * (vacf[n - 1] + vacf[n]) / 3.0;
    return D;
}


double einstein_diffusion(const std::vector<double>& msd, double dt, double t_start, double t_end) {
    double n = 0.0, t_sum = 0.0, y_sum = 0.0;
    const double tol = 1e-6 * dt;   // so the window ends are included despite round-off
    auto in_window = [&](std::size_t k) { return k * dt >= t_start - tol && k * dt <= t_end + tol; };

    for (std::size_t k = 0; k < msd.size(); ++k)
        if (in_window(k)) { n += 1.0; t_sum += k * dt; y_sum += msd[k]; }
    if (n < 2) throw std::runtime_error("einstein_diffusion: fewer than 2 points in the fit window");

    double s_tt = 0.0, s_ty = 0.0;
    for (std::size_t k = 0; k < msd.size(); ++k) {
        if (!in_window(k)) continue;
        const double t = k * dt - t_sum / n;
        s_tt += t * t;
        s_ty += t * (msd[k] - y_sum / n);
    }
    return s_ty / s_tt / 6.0;
}


// ---------------------------------------------------------------- shear viscosity

std::vector<double> mean_stress_acf(const CorrelationCurve& curve) {
    std::vector<double> C(curve.stress[0].size(), 0.0);
    for (const std::vector<double>& s : curve.stress)
        for (std::size_t n = 0; n < C.size(); ++n) C[n] += s[n] / N_SHEAR;
    return C;
}


std::vector<double> viscosity_integral(const std::vector<double>& acf, double dt, double V, double T) {
    if (V <= 0.0 || T <= 0.0) throw std::runtime_error("viscosity_integral: V and T must be positive");
    const double factor = V / (units::KB * T) * units::MPA_S;
    std::vector<double> eta(acf.size(), 0.0);
    for (std::size_t n = 1; n < acf.size(); ++n)
        eta[n] = eta[n - 1] + factor * 0.5 * dt * (acf[n - 1] + acf[n]);
    return eta;
}


// ---------------------------------------------------------------- error bars

MeanError mean_and_error(const std::vector<double>& x) {
    if (x.empty()) throw std::runtime_error("mean_and_error: no values");
    const double n = static_cast<double>(x.size());
    MeanError r;
    for (double v : x) r.mean += v / n;
    double s2 = 0.0;
    for (double v : x) s2 += (v - r.mean) * (v - r.mean);
    r.error = (x.size() > 1) ? std::sqrt(s2 / (n - 1.0) / n) : std::numeric_limits<double>::quiet_NaN();
    return r;
}
