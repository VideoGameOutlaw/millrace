#include <cmath>
#include <cstddef>
#include <vector>

#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

Sim block(Method m) {
    SimConfig cfg;
    cfg.nx = 24;
    cfg.ny = 24;
    cfg.dx = 1.0 / 24.0;
    cfg.method = m;
    cfg.flip_blend = 1.0;
    Sim sim(cfg);
    Rng rng(7);
    sim.fill_rect(0.2, 0.2, 0.8, 0.8, rng);
    return sim;
}

}  // namespace

TEST(transfer_constant_field_is_exact_for_every_method) {
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    for (Method m : methods) {
        Sim sim = block(m);
        for (std::size_t p = 0; p < sim.particles.size(); ++p) {
            sim.particles.vx[p] = 0.75;
            sim.particles.vy[p] = -1.25;
        }
        sim.particles_to_grid();
        double worst = 0.0;
        int faces = 0;
        for (std::size_t k = 0; k < sim.grid.u.data().size(); ++k) {
            if (sim.valid_u.data()[k] == 0) continue;
            worst = std::fmax(worst, std::fabs(sim.grid.u.data()[k] - 0.75));
            ++faces;
        }
        for (std::size_t k = 0; k < sim.grid.v.data().size(); ++k) {
            if (sim.valid_v.data()[k] == 0) continue;
            worst = std::fmax(worst, std::fabs(sim.grid.v.data()[k] + 1.25));
        }
        CHECK(faces > 200);
        CHECK(worst < 1e-13);
    }
}

// A linear velocity field with matching affine matrices lands on the grid
// exactly, and the gather returns both the velocity and the gradient.
TEST(transfer_apic_reproduces_linear_fields) {
    Sim sim = block(Method::APIC);
    const double a = 0.3, b = -0.7, c = 1.1, d = -0.3, e = 0.2, f = -0.4;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double x = sim.particles.x[p];
        const double y = sim.particles.y[p];
        sim.particles.vx[p] = a * x + b * y + e;
        sim.particles.vy[p] = c * x + d * y + f;
        sim.particles.cxx[p] = a;
        sim.particles.cxy[p] = b;
        sim.particles.cyx[p] = c;
        sim.particles.cyy[p] = d;
    }
    const std::vector<double> vx0 = sim.particles.vx;
    sim.particles_to_grid();
    const double dx = sim.cfg.dx;
    double grid_error = 0.0;
    for (int j = 0; j < sim.cfg.ny; ++j) {
        for (int i = 0; i <= sim.cfg.nx; ++i) {
            if (sim.valid_u(i, j) == 0) continue;
            const double exact = a * (i * dx) + b * ((j + 0.5) * dx) + e;
            grid_error = std::fmax(grid_error, std::fabs(sim.grid.u(i, j) - exact));
        }
    }
    CHECK(grid_error < 1e-13);
    sim.grid_to_particles();
    double v_error = 0.0, c_error = 0.0;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        v_error = std::fmax(v_error, std::fabs(sim.particles.vx[p] - vx0[p]));
        c_error = std::fmax(c_error, std::fabs(sim.particles.cxx[p] - a));
        c_error = std::fmax(c_error, std::fabs(sim.particles.cxy[p] - b));
        c_error = std::fmax(c_error, std::fabs(sim.particles.cyx[p] - c));
        c_error = std::fmax(c_error, std::fabs(sim.particles.cyy[p] - d));
    }
    CHECK(v_error < 1e-13);
    CHECK(c_error < 1e-11);
}

// The same linear field through PIC is smeared: the grid value is the field
// at the weighted centroid of the particles, not at the face.
TEST(transfer_pic_smears_linear_fields) {
    Sim sim = block(Method::PIC);
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        sim.particles.vx[p] = -0.7 * sim.particles.y[p];
        sim.particles.vy[p] = 1.1 * sim.particles.x[p];
    }
    const std::vector<double> vx0 = sim.particles.vx;
    sim.particles_to_grid();
    sim.grid_to_particles();
    double change = 0.0;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        change = std::fmax(change, std::fabs(sim.particles.vx[p] - vx0[p]));
    }
    CHECK(change > 1e-4);
}

// With nothing changing on the grid, pure FLIP adds a zero increment.
TEST(transfer_flip_round_trip_keeps_particle_velocities) {
    Sim sim = block(Method::FLIP);
    Rng rng(3);
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double a = rng.uniform();
        const double b = rng.uniform();
        sim.particles.vx[p] = a - 0.5;
        sim.particles.vy[p] = b - 0.5;
    }
    const std::vector<double> vx0 = sim.particles.vx;
    const std::vector<double> vy0 = sim.particles.vy;
    // A step of length zero applies no force and no pressure, so the grid
    // increment that FLIP adds to each particle is zero.
    Sim stepped = sim;
    stepped.step(0.0);
    double change = 0.0;
    for (std::size_t p = 0; p < stepped.particles.size(); ++p) {
        change = std::fmax(change, std::fabs(stepped.particles.vx[p] - vx0[p]));
        change = std::fmax(change, std::fabs(stepped.particles.vy[p] - vy0[p]));
    }
    CHECK(change < 1e-12);
}

TEST(transfer_stir_pulls_only_nearby_particles) {
    Sim sim = block(Method::PIC);
    sim.stir(0.5, 0.5, 0.1, 2.0, 0.0, 1.0);
    int moved = 0;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double ex = sim.particles.x[p] - 0.5;
        const double ey = sim.particles.y[p] - 0.5;
        const bool inside = ex * ex + ey * ey < 0.01;
        if (inside) {
            ++moved;
            CHECK(sim.particles.vx[p] > 0.0 && sim.particles.vx[p] <= 2.0);
        } else {
            CHECK(sim.particles.vx[p] == 0.0);
        }
    }
    CHECK(moved > 20);
}
