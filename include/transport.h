// header file for transport.cpp

// transport coefficients from equilibrium time correlation functions (diffusion, shear viscosity).
// One NVT (Nose-Hoover chain) run supplies starting configurations; correlation functions are
// measured on NVE branches, which are copies, so the NVT run never notices them.
//
//   method     NVE branches            time origins per branch    independent estimates
//   direct     n_snapshots, short      1 (t = 0)                  one per snapshot
//   single     1, long                 many                       n_blocks pieces of the run
//   combined   n_snapshots, longer     many                       one per snapshot

#pragma once
#include <array>
#include <string>
#include <vector>
#include "correlation.h"
#include "force.h"
#include "params.h"
#include "system.h"

// One independent estimate: a snapshot's NVE run, or one block of the single long run
struct TransportBlock {
    int snapshot = 0;               // which NVT snapshot the NVE run started from
    double t_snapshot = 0.0;        // NVT time of that snapshot, ps
    double E = 0.0;                 // K + U at the start of the NVE run, amu A^2 / ps^2
    double T_mean = 0.0;            // <T_kin> over this part of the NVE run, K
    double drift = 0.0;             // largest |(E_k - E) / E| over this part
    CorrelationCurve curve;
    double D_vacf = 0.0;            // A^2 / ps, Green-Kubo, integrated to corr_steps
    double D_msd = 0.0;             // A^2 / ps, Einstein, slope over [fit_start, fit_end]
    double eta = 0.0;               // mPa s, eqn. (13.3.18), integrated to visc_cutoff
    std::array<double, N_SHEAR> eta_component{};   // the same from each shear component alone
};

// Fills D_vacf, D_msd, eta and eta_component from block.curve
void evaluate_block(TransportBlock& block, const Params& p);

// Mean, standard deviation and standard error of K + U along the NVT run
struct EnergyStats {
    double mean = 0.0;
    double sd = 0.0;
    double error = 0.0;             // of the mean, from 10 blocks (allows for correlated steps)
};

EnergyStats energy_stats(const std::vector<double>& E);

// |E - mean| <= tol * sd
bool energy_matches(double E, const EnergyStats& stats, double tol);

// NVE run of p.nve_steps from `sys` (passed by value: the caller's system is untouched)
std::vector<TransportBlock> run_nve(System sys, const LennardJones& lj, const Params& p, int snapshot);

// Whole calculation for p.method; writes the output files and returns every estimate
std::vector<TransportBlock> run_transport(const Params& p);

// Merges finished jobs that differ only in seed (and number of snapshots): reads
// <prefix>corr_blocks.dat of each, then writes the usual result files under p.output_prefix.
// Throws if the jobs' settings differ from p or if two jobs share a seed.
std::vector<TransportBlock> combine_runs(const Params& p, const std::vector<std::string>& prefixes);

