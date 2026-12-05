#include <cstddef>
#include <cstdint>

#include "millrace/rng.hpp"
#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

Sim run(std::uint32_t seed, Method m, bool cfl) {
    SceneOptions opt;
    opt.name = "parity";
    opt.nx = 40;
    opt.method = m;
    opt.seed = seed;
    Sim sim = make_scene(opt);
    for (int k = 0; k < 40; ++k) {
        scene_pre_step("parity", sim, k);
        if (cfl) sim.advance(0.01);
        else sim.step(0.004);
    }
    return sim;
}

bool identical(const Sim& a, const Sim& b) {
    if (a.particles.size() != b.particles.size()) return false;
    for (std::size_t p = 0; p < a.particles.size(); ++p) {
        if (a.particles.x[p] != b.particles.x[p] || a.particles.y[p] != b.particles.y[p] ||
            a.particles.vx[p] != b.particles.vx[p] || a.particles.vy[p] != b.particles.vy[p]) {
            return false;
        }
    }
    return true;
}

}  // namespace

TEST(determinism_generator_sequence_is_pinned) {
    Rng rng(1);
    const std::uint32_t a = rng.next();
    const std::uint32_t b = rng.next();
    const std::uint32_t c = rng.next();
    CHECK(a == 366695812u);
    CHECK(b == 2450959377u);
    CHECK(c == 3036763323u);
    const double u = Rng(123).uniform();
    CHECK(u >= 0.0 && u < 1.0);
}

TEST(determinism_same_seed_same_bits) {
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    for (Method m : methods) {
        CHECK(identical(run(1, m, false), run(1, m, false)));
        CHECK(identical(run(1, m, true), run(1, m, true)));
    }
}

TEST(determinism_seed_and_method_change_the_result) {
    CHECK(!identical(run(1, Method::FLIP, false), run(2, Method::FLIP, false)));
    CHECK(!identical(run(1, Method::FLIP, false), run(1, Method::APIC, false)));
    CHECK(!identical(run(1, Method::PIC, false), run(1, Method::APIC, false)));
}
