#include <cmath>
#include <cstddef>
#include <cstdio>

#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

const Method kMethods[3] = {Method::PIC, Method::FLIP, Method::APIC};
const char* const kNames[3] = {"PIC", "FLIP", "APIC"};

Sim scene(const char* name, Method m, int nx) {
    SceneOptions opt;
    opt.name = name;
    opt.nx = nx;
    opt.method = m;
    return make_scene(opt);
}

// Every particle finite, inside the box and with a finite velocity.
bool all_inside(const Sim& sim) {
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double x = sim.particles.x[p];
        const double y = sim.particles.y[p];
        if (!(x > 0.0 && x < sim.width() && y > 0.0 && y < sim.height())) return false;
        if (!std::isfinite(sim.particles.vx[p]) || !std::isfinite(sim.particles.vy[p])) return false;
    }
    return true;
}

}  // namespace

// Fixed steps far above the CFL limit (particles cross about six cells per
// step once the column collapses) are inaccurate but must not blow up.
TEST(robust_steps_above_the_cfl_limit_stay_finite) {
    for (int m = 0; m < 3; ++m) {
        Sim sim = scene("dam", kMethods[m], 48);
        const std::size_t count = sim.particles.size();
        const double energy_scale = sim.particle_mass() * static_cast<double>(count) * 9.81 * 2.0;
        double worst_cfl = 0.0;
        for (int k = 0; k < 30; ++k) {
            sim.step(0.1);
            worst_cfl = std::fmax(worst_cfl, sim.max_speed() * 0.1 / sim.cfg.dx);
            CHECK(sim.stats.pcg_converged);
        }
        std::printf("  %s: largest CFL number %.1f, kinetic energy %.3f of m g h0\n", kNames[m],
                    worst_cfl, sim.kinetic_energy() / energy_scale);
        CHECK(sim.particles.size() == count);
        CHECK(all_inside(sim));
        CHECK(worst_cfl > 3.0);
        // The liquid started at rest with a mean height of h0 / 2, so its
        // kinetic energy can never exceed m g h0 / 2 in an exact solution.
        CHECK(sim.kinetic_energy() < energy_scale);
    }
}

// The dam break washes over the round post; no particle may end up in it.
TEST(robust_particles_do_not_leak_into_the_post) {
    for (int m = 0; m < 3; ++m) {
        Sim sim = scene("obstacle", kMethods[m], 64);
        const std::size_t count = sim.particles.size();
        double deepest = 0.0;
        for (int frame = 0; frame < 75; ++frame) {
            sim.advance(0.02);
            for (std::size_t p = 0; p < sim.particles.size(); ++p) {
                const double ex = sim.particles.x[p] - 2.6;
                const double ey = sim.particles.y[p];
                deepest = std::fmax(deepest, 0.45 - std::sqrt(ex * ex + ey * ey));
            }
        }
        std::printf("  %s: deepest particle over 1.5 s is %.4f cells inside the post\n", kNames[m],
                    deepest / sim.cfg.dx);
        CHECK(sim.particles.size() == count);
        CHECK(all_inside(sim));
        CHECK(deepest < 0.1 * sim.cfg.dx);
    }
}

// A particle with an absurd speed would ask for a vanishing time step.
// advance() caps the number of sub-steps instead of looping forever.
TEST(robust_advance_caps_the_substeps) {
    Sim sim = scene("tank", Method::FLIP, 16);
    sim.particles.vx[0] = 1e12;
    const int steps = sim.advance(0.01);
    std::printf("  %d sub-steps\n", steps);
    CHECK(steps >= 1);
    CHECK(steps <= 10001);
    CHECK_NEAR(sim.time, 0.01, 1e-9);
    CHECK(all_inside(sim));

    // Non-finite input ends at once and reports a failed solve.
    Sim bad = scene("tank", Method::PIC, 16);
    bad.particles.vy[0] = std::nan("");
    CHECK(bad.advance(0.01) == 1);
    CHECK(!bad.stats.pcg_converged);
    CHECK(bad.stats.pcg_iterations == 0);
}

TEST(robust_advance_of_no_time_does_nothing) {
    Sim sim = scene("tank", Method::APIC, 16);
    CHECK(sim.advance(0.0) == 0);
    CHECK(sim.advance(-1.0) == 0);
    CHECK(sim.time == 0.0);
}
