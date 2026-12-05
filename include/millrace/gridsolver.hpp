// Grid-only reference solver: semi-Lagrangian advection, explicit viscosity
// and the same pressure projection, for a box that is full of fluid.
#pragma once

#include "millrace/grid.hpp"
#include "millrace/pressure.hpp"

namespace millrace {

class GridSolver {
public:
    GridSolver(int nx, int ny, double dx, double viscosity);

    void step(double dt);
    double kinetic_energy() const;  // per unit density

    MacGrid vel;
    double viscosity;
    PcgOptions pcg;
    SolveStats last_solve;
    double max_divergence_after = 0.0;

private:
    void advect(double dt);
    void diffuse(double dt);
    void project(double dt);

    Grid2<double> phi_;
    Grid2<double> wu_;
    Grid2<double> wv_;
    Grid2<double> pressure_;
    Grid2<int> valid_u_;
    Grid2<int> valid_v_;
    PressureSystem system_;
};

}  // namespace millrace
