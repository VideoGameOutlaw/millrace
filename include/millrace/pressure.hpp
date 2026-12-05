// Pressure projection: a symmetric 5-point system stored as stencil arrays
// (no assembled sparse matrix) and a preconditioned conjugate gradient solver.
#pragma once

#include "millrace/grid.hpp"

namespace millrace {

// A(i,j;i,j) = diag, A(i,j;i+1,j) = plus_i, A(i,j;i,j+1) = plus_j.
// Cells with diag == 0 are not unknowns.
struct PressureSystem {
    Grid2<double> diag;
    Grid2<double> plus_i;
    Grid2<double> plus_j;
    Grid2<double> rhs;
    int active = 0;
};

enum class Precond { None, Jacobi, MIC0 };

struct PcgOptions {
    double tolerance = 1e-8;  // on max|r| / max|b|
    int max_iterations = 4000;
    Precond precond = Precond::MIC0;
    // MIC(0) blend: 0 is plain incomplete Cholesky, 1 is fully modified.
    double mic_tau = 0.97;
};

struct SolveStats {
    int iterations = 0;
    double relative_residual = 0.0;
    bool converged = true;
};

// Liquid fraction of the segment between two liquid level-set samples.
double liquid_fraction(double a, double b);

// Builds the system for cells with liquid_phi < 0.
//   wu, wv     open fraction of each face (variational solid boundary)
//   liquid_phi cell-centred level set, negative in liquid (ghost-fluid surface)
//   scale      dt / (rho * dx * dx)
// The right-hand side is minus the weighted divergence, in 1/s.
void build_pressure_system(const Grid2<double>& liquid_phi, const Grid2<double>& wu,
                           const Grid2<double>& wv, const MacGrid& vel, double scale,
                           PressureSystem& sys);

// y = A x.
void apply_system(const PressureSystem& sys, const Grid2<double>& x, Grid2<double>& y);

SolveStats solve_pcg(const PressureSystem& sys, Grid2<double>& p, const PcgOptions& opt);

// Subtracts the pressure gradient from every open face that touches liquid and
// sets the flag of those faces in valid_u / valid_v. Flags that are already
// set are kept: such faces hold a velocity that needs no pressure.
void subtract_pressure_gradient(const Grid2<double>& liquid_phi, const Grid2<double>& wu,
                                const Grid2<double>& wv, const Grid2<double>& p,
                                double dt_over_rho, MacGrid& vel, Grid2<int>& valid_u,
                                Grid2<int>& valid_v);

// Largest |weighted divergence| over liquid cells, in 1/s.
double max_divergence(const Grid2<double>& liquid_phi, const Grid2<double>& wu,
                      const Grid2<double>& wv, const MacGrid& vel);

// Spreads valid values into invalid neighbours, one ring per layer.
void extrapolate(Grid2<double>& f, Grid2<int>& valid, int layers);

}  // namespace millrace
