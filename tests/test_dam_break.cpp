#include <cmath>
#include <cstdio>

#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

// Column of width a = 1 and height h0 = 2 released in a 5 x 2.5 box.
const double kGravity = 9.81;
const double kColumnWidth = 1.0;
const double kColumnHeight = 2.0;

Sim dam(Method m, int nx) {
    SceneOptions opt;
    opt.name = "dam";
    opt.nx = nx;
    opt.method = m;
    return make_scene(opt);
}

// Front position at t = 0.5 s, when it has travelled about two column widths
// and is still far from the right wall.
double front_at_half_second(Method m, int nx) {
    Sim sim = dam(m, nx);
    for (int frame = 0; frame < 10; ++frame) sim.advance(0.05);
    return sim.front_x();
}

}  // namespace

// Ritter's shallow-water solution for a dam break over a dry bed has the
// front moving at exactly 2 sqrt(g h0). That is for an endless reservoir with
// hydrostatic pressure; a finite column with vertical acceleration is slower,
// so the simulated front must stay below it at every moment.
TEST(dam_break_front_stays_below_ritter_speed) {
    const double ritter = 2.0 * std::sqrt(kGravity * kColumnHeight);
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    const char* names[3] = {"PIC", "FLIP", "APIC"};
    for (int m = 0; m < 3; ++m) {
        Sim sim = dam(methods[m], 100);
        const double frame = 0.05;
        double previous = sim.front_x();
        double fastest = 0.0;
        CHECK(previous <= kColumnWidth);
        for (int k = 1; k <= 12; ++k) {
            sim.advance(frame);
            const double x = sim.front_x();
            CHECK(x > previous);  // the front only moves forward
            CHECK(x - kColumnWidth < ritter * sim.time);
            fastest = std::fmax(fastest, (x - previous) / frame);
            previous = x;
        }
        std::printf("  %s: fastest front speed %.3f m/s = %.2f of Ritter's %.3f, front %.3f at t = %.2f\n",
                    names[m], fastest, fastest / ritter, ritter, previous, sim.time);
        CHECK(fastest < ritter);
        // Not an analytic bound: a band around the measured 0.75 to 0.78 that
        // catches a front that stalls.
        CHECK(fastest > 0.6 * ritter);
    }
}

// Without a trusted experimental table the solver is compared with itself:
// the front position has to settle as the grid is refined, and the three
// transfer methods have to agree on it.
TEST(dam_break_front_converges_under_refinement) {
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    const char* names[3] = {"PIC", "FLIP", "APIC"};
    double fine[3] = {0.0, 0.0, 0.0};
    for (int m = 0; m < 3; ++m) {
        const double x40 = front_at_half_second(methods[m], 40);
        const double x80 = front_at_half_second(methods[m], 80);
        const double x160 = front_at_half_second(methods[m], 160);
        fine[m] = x160;
        const double travel = x160 - kColumnWidth;
        std::printf("  %s: front at t = 0.5 on 40/80/160 cells: %.4f %.4f %.4f (last change %.2f%% of the travel)\n",
                    names[m], x40, x80, x160, 100.0 * std::fabs(x160 - x80) / travel);
        CHECK(travel > 1.5 && travel < 2.5);
        CHECK(std::fabs(x160 - x80) < 0.04 * travel);
        CHECK(std::fabs(x80 - x40) < 0.10 * travel);
    }
    CHECK(std::fabs(fine[1] - fine[2]) < 0.03 * (fine[2] - kColumnWidth));
    CHECK(std::fabs(fine[0] - fine[2]) < 0.05 * (fine[2] - kColumnWidth));
}
