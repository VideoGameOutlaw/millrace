#include <cmath>
#include <cstddef>
#include <cstdio>
#include <vector>

#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

// Gravity for one step on a flat analytic surface: the exact pressure is
// linear, so the projected velocity must vanish to solver tolerance.
void analytic_rest(bool round_tank, double level) {
    SimConfig cfg;
    cfg.nx = 32;
    cfg.ny = 32;
    cfg.dx = 1.0 / 32.0;
    cfg.rho = 1000.0;
    cfg.pcg.tolerance = 1e-13;
    Sim sim(cfg);
    if (round_tank) {
        std::vector<SolidShape> shapes;
        SolidShape s;
        s.kind = SolidShape::CircleContainer;
        s.cx = 0.5;
        s.cy = 0.5;
        s.r = 0.43;
        shapes.push_back(s);
        sim.set_solids(shapes);
    }
    for (int j = 0; j < 32; ++j) {
        for (int i = 0; i < 32; ++i) sim.liquid_phi(i, j) = (j + 0.5) * cfg.dx - level;
    }
    const double dt = 0.01;
    sim.grid.v.fill(dt * cfg.gy);
    sim.project(dt);
    CHECK(sim.stats.pcg_converged);
    CHECK(sim.stats.active_cells > 150);

    double worst_v = 0.0, worst_p = 0.0;
    for (int j = 0; j < 32; ++j) {
        for (int i = 0; i < 32; ++i) {
            if (!(sim.liquid_phi(i, j) < 0.0)) continue;
            // Faces of a liquid cell that are at least partly open.
            if (sim.weight_u(i, j) > 0.0) worst_v = std::fmax(worst_v, std::fabs(sim.grid.u(i, j)));
            if (sim.weight_u(i + 1, j) > 0.0) worst_v = std::fmax(worst_v, std::fabs(sim.grid.u(i + 1, j)));
            if (sim.weight_v(i, j) > 0.0) worst_v = std::fmax(worst_v, std::fabs(sim.grid.v(i, j)));
            if (sim.weight_v(i, j + 1) > 0.0) worst_v = std::fmax(worst_v, std::fabs(sim.grid.v(i, j + 1)));
            const bool open = sim.weight_u(i, j) + sim.weight_u(i + 1, j) + sim.weight_v(i, j) +
                                  sim.weight_v(i, j + 1) > 0.0;
            if (!open) continue;
            const double exact = cfg.rho * 9.81 * (level - (j + 0.5) * cfg.dx);
            worst_p = std::fmax(worst_p, std::fabs(sim.pressure(i, j) - exact));
        }
    }
    std::printf("  %s: max |v| %.3e m/s, max pressure error %.3e Pa\n",
                round_tank ? "round tank" : "box", worst_v, worst_p);
    CHECK(worst_v < 1e-10);
    CHECK(worst_p < 1e-6);
}

}  // namespace

TEST(hydrostatic_box_flat_surface_is_exact) { analytic_rest(false, 0.6131); }

TEST(hydrostatic_round_tank_flat_surface_is_exact) { analytic_rest(true, 0.4713); }

// The full particle pipeline has a bumpy particle level set, so a resting
// tank picks up small spurious currents. They must stay bounded.
TEST(hydrostatic_particle_tank_stays_near_rest) {
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    const char* names[3] = {"PIC", "FLIP", "APIC"};
    const double wave = std::sqrt(9.81 * 0.6);  // shallow-water wave speed
    for (int m = 0; m < 3; ++m) {
        SceneOptions opt;
        opt.name = "tank";
        opt.nx = 64;
        opt.method = methods[m];
        Sim sim = make_scene(opt);
        double worst = 0.0;
        double top0 = 0.0, top1 = 0.0;
        for (std::size_t p = 0; p < sim.particles.size(); ++p) top0 = std::fmax(top0, sim.particles.y[p]);
        for (int frame = 0; frame < 100; ++frame) {
            sim.advance(0.02);
            worst = std::fmax(worst, sim.max_speed());
        }
        for (std::size_t p = 0; p < sim.particles.size(); ++p) top1 = std::fmax(top1, sim.particles.y[p]);
        std::printf("  %s: max speed over 2 s = %.4f m/s (%.2f%% of sqrt(g h)), top %.4f -> %.4f\n",
                    names[m], worst, 100.0 * worst / wave, top0, top1);
        CHECK(worst < 0.08 * wave);
        CHECK(std::fabs(top1 - top0) < 1.0 * sim.cfg.dx);
    }
}
