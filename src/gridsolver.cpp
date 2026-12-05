#include "millrace/gridsolver.hpp"

#include <cstddef>
#include <vector>

#include "millrace/solid.hpp"

namespace millrace {

GridSolver::GridSolver(int nx, int ny, double dx, double viscosity_)
    : vel(nx, ny, dx), viscosity(viscosity_), phi_(nx, ny, -0.5 * dx) {
    const Grid2<double> solid = make_solid_phi(nx, ny, dx, std::vector<SolidShape>());
    compute_face_weights(solid, wu_, wv_);
}

// Trace each face sample back along the flow with the midpoint rule and
// take the bilinearly interpolated old value there.
void GridSolver::advect(double dt) {
    const double dx = vel.dx;
    const MacGrid old = vel;
    for (int j = 0; j < vel.ny; ++j) {
        for (int i = 1; i < vel.nx; ++i) {
            const double x = static_cast<double>(i) * dx;
            const double y = (static_cast<double>(j) + 0.5) * dx;
            const double u1 = old.u(i, j);
            const double v1 = old.sample_v(x, y);
            const double mx = x - 0.5 * dt * u1;
            const double my = y - 0.5 * dt * v1;
            const double u2 = old.sample_u(mx, my);
            const double v2 = old.sample_v(mx, my);
            vel.u(i, j) = old.sample_u(x - dt * u2, y - dt * v2);
        }
    }
    for (int j = 1; j < vel.ny; ++j) {
        for (int i = 0; i < vel.nx; ++i) {
            const double x = (static_cast<double>(i) + 0.5) * dx;
            const double y = static_cast<double>(j) * dx;
            const double u1 = old.sample_u(x, y);
            const double v1 = old.v(i, j);
            const double mx = x - 0.5 * dt * u1;
            const double my = y - 0.5 * dt * v1;
            const double u2 = old.sample_u(mx, my);
            const double v2 = old.sample_v(mx, my);
            vel.v(i, j) = old.sample_v(x - dt * u2, y - dt * v2);
        }
    }
}

// Explicit diffusion with free-slip walls, sub-stepped to stay stable.
void GridSolver::diffuse(double dt) {
    if (!(viscosity > 0.0)) return;
    const double dx = vel.dx;
    const int nx = vel.nx;
    const int ny = vel.ny;
    const double limit = 0.2 * dx * dx / viscosity;
    int sub = 1;
    while (dt / static_cast<double>(sub) > limit) ++sub;
    const double k = viscosity * (dt / static_cast<double>(sub)) / (dx * dx);
    for (int s = 0; s < sub; ++s) {
        const MacGrid old = vel;
        for (int j = 0; j < ny; ++j) {
            const int jm = j > 0 ? j - 1 : j;
            const int jp = j + 1 < ny ? j + 1 : j;
            for (int i = 1; i < nx; ++i) {
                const double lap = old.u(i - 1, j) + old.u(i + 1, j) + old.u(i, jm) +
                                   old.u(i, jp) - 4.0 * old.u(i, j);
                vel.u(i, j) = old.u(i, j) + k * lap;
            }
        }
        for (int j = 1; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const int im = i > 0 ? i - 1 : i;
                const int ip = i + 1 < nx ? i + 1 : i;
                const double lap = old.v(im, j) + old.v(ip, j) + old.v(i, j - 1) +
                                   old.v(i, j + 1) - 4.0 * old.v(i, j);
                vel.v(i, j) = old.v(i, j) + k * lap;
            }
        }
    }
}

void GridSolver::project(double dt) {
    const double scale = dt / (vel.dx * vel.dx);
    build_pressure_system(phi_, wu_, wv_, vel, scale, system_);
    last_solve = solve_pcg(system_, pressure_, pcg);
    subtract_pressure_gradient(phi_, wu_, wv_, pressure_, dt, vel, valid_u_, valid_v_);
    max_divergence_after = max_divergence(phi_, wu_, wv_, vel);
}

void GridSolver::step(double dt) {
    advect(dt);
    diffuse(dt);
    project(dt);
}

double GridSolver::kinetic_energy() const {
    double s = 0.0;
    for (std::size_t k = 0; k < vel.u.data().size(); ++k) s += vel.u.data()[k] * vel.u.data()[k];
    for (std::size_t k = 0; k < vel.v.data().size(); ++k) s += vel.v.data()[k] * vel.v.data()[k];
    return 0.5 * s * vel.dx * vel.dx;
}

}  // namespace millrace
