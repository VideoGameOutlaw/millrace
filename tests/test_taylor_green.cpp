#include <cmath>
#include <cstddef>
#include <cstdio>

#include "millrace/gridsolver.hpp"
#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

const double kPi = 3.14159265358979323846;

// u = sin x cos y e^(-2 nu t), v = -cos x sin y e^(-2 nu t) on [0, pi]^2
// satisfies the free-slip wall conditions exactly.
struct Result {
    double l2_error;
    double energy_ratio;
};

Result run_grid(int n, double nu, double t_end) {
    const double dx = kPi / static_cast<double>(n);
    GridSolver g(n, n, dx, nu);
    g.pcg.tolerance = 1e-10;
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i <= n; ++i) g.vel.u(i, j) = std::sin(i * dx) * std::cos((j + 0.5) * dx);
    }
    for (int j = 0; j <= n; ++j) {
        for (int i = 0; i < n; ++i) g.vel.v(i, j) = -std::cos((i + 0.5) * dx) * std::sin(j * dx);
    }
    const double e0 = g.kinetic_energy();
    const int steps = static_cast<int>(std::ceil(t_end / (0.5 * dx)));
    const double dt = t_end / static_cast<double>(steps);
    for (int s = 0; s < steps; ++s) g.step(dt);
    const double decay = std::exp(-2.0 * nu * t_end);
    double sum = 0.0;
    int count = 0;
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i <= n; ++i) {
            const double exact = std::sin(i * dx) * std::cos((j + 0.5) * dx) * decay;
            const double d = g.vel.u(i, j) - exact;
            sum += d * d;
            ++count;
        }
    }
    Result r;
    r.l2_error = std::sqrt(sum / static_cast<double>(count));
    r.energy_ratio = g.kinetic_energy() / e0;
    return r;
}

double particle_energy_ratio(Method m, double blend) {
    SceneOptions opt;
    opt.name = "taylor";
    opt.nx = 32;
    opt.method = m;
    opt.flip_blend = blend;
    Sim sim = make_scene(opt);
    const double e0 = sim.kinetic_energy();
    for (int frame = 0; frame < 20; ++frame) sim.advance(0.05);
    return sim.kinetic_energy() / e0;
}

}  // namespace

TEST(taylor_green_viscous_decay_converges) {
    const double nu = 0.1;
    const double t_end = 1.0;
    const Result r16 = run_grid(16, nu, t_end);
    const Result r32 = run_grid(32, nu, t_end);
    const Result r64 = run_grid(64, nu, t_end);
    const double order_a = std::log(r16.l2_error / r32.l2_error) / std::log(2.0);
    const double order_b = std::log(r32.l2_error / r64.l2_error) / std::log(2.0);
    const double exact_ratio = std::exp(-4.0 * nu * t_end);
    std::printf("  L2 error 16/32/64: %.3e %.3e %.3e, orders %.2f %.2f\n", r16.l2_error,
                r32.l2_error, r64.l2_error, order_a, order_b);
    std::printf("  energy ratio at 64: %.5f, analytic %.5f\n", r64.energy_ratio, exact_ratio);
    CHECK(r32.l2_error < r16.l2_error);
    CHECK(r64.l2_error < r32.l2_error);
    CHECK(order_a > 0.8 && order_a < 2.5);
    CHECK(order_b > 0.8 && order_b < 2.5);
    CHECK(r64.l2_error < 0.01);
    // Semi-Lagrangian interpolation adds diffusion of its own, so the energy
    // decays a few percent faster than the analytic rate.
    CHECK(r64.energy_ratio < exact_ratio);
    CHECK_NEAR(r64.energy_ratio, exact_ratio, 0.04);
}

// Without viscosity the vortex is steady, so any energy loss is numerical.
TEST(taylor_green_inviscid_energy_ranks_the_methods) {
    const Result grid = run_grid(32, 0.0, 1.0);
    const double pic = particle_energy_ratio(Method::PIC, 0.0);
    const double flip = particle_energy_ratio(Method::FLIP, 1.0);
    const double apic = particle_energy_ratio(Method::APIC, 0.0);
    std::printf("  energy kept at t = 1, 32^2: semi-Lagrangian %.4f, PIC %.4f, FLIP %.4f, APIC %.4f\n",
                grid.energy_ratio, pic, flip, apic);
    CHECK(pic < 0.99);
    CHECK(apic > pic + 0.02);
    CHECK(flip > pic + 0.02);
    CHECK(apic < 1.02 && flip < 1.05);
    CHECK(grid.energy_ratio < 1.0);
}
