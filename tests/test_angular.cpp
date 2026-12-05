#include <cmath>
#include <cstddef>
#include <cstdio>

#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

Sim disk(Method m, int nx) {
    SceneOptions opt;
    opt.name = "disk";
    opt.nx = nx;
    opt.method = m;
    opt.flip_blend = 1.0;
    return make_scene(opt);
}

// Fraction of the angular momentum left after `trips` scatter/gather pairs.
double transfer_retention(Method m, int trips) {
    Sim sim = disk(m, 48);
    const double l0 = sim.angular_momentum(0.5, 0.5);
    for (int k = 0; k < trips; ++k) {
        sim.particles_to_grid();
        sim.grid_to_particles();
    }
    return sim.angular_momentum(0.5, 0.5) / l0;
}

double simulated_retention(Method m, int nx, double duration) {
    Sim sim = disk(m, nx);
    const double l0 = sim.angular_momentum(0.5, 0.5);
    for (int frame = 0; frame < 50; ++frame) sim.advance(duration / 50.0);
    return sim.angular_momentum(0.5, 0.5) / l0;
}

}  // namespace

// Rigid rotation is a linear field, which APIC carries exactly; PIC
// averages it away a little on every round trip.
TEST(angular_transfers_apic_conserves_pic_dissipates) {
    const double apic = transfer_retention(Method::APIC, 50);
    const double pic = transfer_retention(Method::PIC, 50);
    std::printf("  50 round trips: APIC keeps %.15f, PIC keeps %.6f\n", apic, pic);
    CHECK_NEAR(apic, 1.0, 1e-11);
    CHECK(pic < 0.96);
    CHECK(pic > 0.0);
}

// Full solver (cut-cell pressure, advection) on liquid spinning in a round
// drum. A free-slip wall exerts no torque, so the exact answer is 1. The
// cut-cell wall is first-order accurate, so every method loses some, and
// PIC loses more through its transfers.
TEST(angular_spinning_drum_apic_beats_pic) {
    const double apic = simulated_retention(Method::APIC, 64, 3.0);
    const double flip = simulated_retention(Method::FLIP, 64, 3.0);
    const double pic = simulated_retention(Method::PIC, 64, 3.0);
    std::printf("  after about one turn: APIC %.4f, FLIP %.4f, PIC %.4f of L0\n", apic, flip, pic);
    CHECK(apic > 0.87);
    CHECK(apic < 1.01);
    CHECK(flip > 0.87);
    CHECK(flip < 1.01);
    CHECK(pic < apic - 0.06);
    CHECK(pic < flip - 0.06);
}

// The loss comes from the wall, so it has to shrink with the cell size:
// about half per doubling of the resolution.
TEST(angular_drum_loss_shrinks_with_resolution) {
    const double loss24 = 1.0 - simulated_retention(Method::APIC, 24, 3.0);
    const double loss48 = 1.0 - simulated_retention(Method::APIC, 48, 3.0);
    const double loss96 = 1.0 - simulated_retention(Method::APIC, 96, 3.0);
    std::printf("  APIC loss per turn at 24/48/96 cells: %.4f %.4f %.4f\n", loss24, loss48, loss96);
    CHECK(loss24 > 0.0 && loss48 > 0.0 && loss96 > 0.0);
    CHECK(loss48 < 0.75 * loss24);
    CHECK(loss96 < 0.75 * loss48);
    CHECK(loss96 < 0.07);
}

// No particle may end up inside the drum wall.
TEST(angular_drum_keeps_particles_inside) {
    Sim sim = disk(Method::FLIP, 48);
    const std::size_t count = sim.particles.size();
    for (int frame = 0; frame < 30; ++frame) sim.advance(0.05);
    CHECK(sim.particles.size() == count);
    double deepest = 0.0;
    for (std::size_t p = 0; p < sim.particles.size(); ++p) {
        const double ex = sim.particles.x[p] - 0.5;
        const double ey = sim.particles.y[p] - 0.5;
        deepest = std::fmax(deepest, std::sqrt(ex * ex + ey * ey) - 0.42);
    }
    std::printf("  deepest particle is %.4f cells past the wall\n", deepest / sim.cfg.dx);
    // The wall is the bilinear interpolant of the nodal distance, which sits
    // within a few percent of a cell of the true circle.
    CHECK(deepest < 0.1 * sim.cfg.dx);
}
