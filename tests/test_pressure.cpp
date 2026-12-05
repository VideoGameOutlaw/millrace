#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "millrace/gridsolver.hpp"
#include "millrace/sim.hpp"
#include "test.hpp"

using namespace millrace;

namespace {

// A tank with a round post, a flat analytic free surface and a random
// (strongly divergent) velocity field.
Sim random_tank(int n, bool post, std::uint32_t seed) {
    SimConfig cfg;
    cfg.nx = n;
    cfg.ny = n;
    cfg.dx = 1.0 / static_cast<double>(n);
    cfg.pcg.tolerance = 1e-12;
    Sim sim(cfg);
    if (post) {
        std::vector<SolidShape> shapes;
        SolidShape s;
        s.kind = SolidShape::CircleObstacle;
        s.cx = 0.37;
        s.cy = 0.31;
        s.r = 0.17;
        shapes.push_back(s);
        sim.set_solids(shapes);
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) sim.liquid_phi(i, j) = (j + 0.5) * cfg.dx - 0.8031;
    }
    Rng rng(seed);
    for (std::size_t k = 0; k < sim.grid.u.data().size(); ++k) sim.grid.u.data()[k] = rng.uniform() - 0.5;
    for (std::size_t k = 0; k < sim.grid.v.data().size(); ++k) sim.grid.v.data()[k] = rng.uniform() - 0.5;
    return sim;
}

int iterations(int n, Precond pre) {
    Sim sim = random_tank(n, false, 11);
    PressureSystem sys;
    build_pressure_system(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid, 1.0, sys);
    PcgOptions opt;
    opt.tolerance = 1e-8;
    opt.precond = pre;
    Grid2<double> p;
    const SolveStats s = solve_pcg(sys, p, opt);
    CHECK(s.converged);
    return s.iterations;
}

}  // namespace

TEST(pressure_projection_removes_divergence) {
    Sim sim = random_tank(48, true, 5);
    const double before = max_divergence(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid);
    sim.project(0.01);
    std::printf("  divergence before %.3e, after %.3e, %d iterations\n", before,
                sim.stats.max_divergence, sim.stats.pcg_iterations);
    CHECK(before > 1.0);
    CHECK(sim.stats.pcg_converged);
    CHECK(sim.stats.max_divergence < 1e-9 * before);
}

// Assemble the operator densely from apply_system, solve with Gaussian
// elimination and compare with PCG.
TEST(pressure_pcg_matches_dense_solve) {
    Sim sim = random_tank(12, true, 9);
    PressureSystem sys;
    build_pressure_system(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid, 0.7, sys);
    const int n = 12;
    const std::size_t m = static_cast<std::size_t>(n * n);
    std::vector<std::vector<double> > a(m, std::vector<double>(m + 1u, 0.0));
    Grid2<double> e(n, n, 0.0), col(n, n, 0.0);
    for (std::size_t c = 0; c < m; ++c) {
        e.fill(0.0);
        e.data()[c] = 1.0;
        apply_system(sys, e, col);
        for (std::size_t r = 0; r < m; ++r) a[r][c] = col.data()[r];
    }
    double asym = 0.0;
    int unknowns = 0;
    for (std::size_t r = 0; r < m; ++r) {
        for (std::size_t c = 0; c < m; ++c) asym = std::fmax(asym, std::fabs(a[r][c] - a[c][r]));
        if (a[r][r] == 0.0) a[r][r] = 1.0;  // not an unknown: p = 0
        else ++unknowns;
        a[r][m] = sys.rhs.data()[r];
    }
    CHECK(asym == 0.0);
    CHECK(unknowns == sys.active);
    CHECK(unknowns > 80 && unknowns < 144);
    for (std::size_t k = 0; k < m; ++k) {
        std::size_t piv = k;
        for (std::size_t r = k + 1u; r < m; ++r) {
            if (std::fabs(a[r][k]) > std::fabs(a[piv][k])) piv = r;
        }
        a[k].swap(a[piv]);
        for (std::size_t r = k + 1u; r < m; ++r) {
            const double f = a[r][k] / a[k][k];
            if (f == 0.0) continue;
            for (std::size_t c = k; c <= m; ++c) a[r][c] -= f * a[k][c];
        }
    }
    std::vector<double> x(m, 0.0);
    for (std::size_t k = m; k-- > 0u;) {
        double s = a[k][m];
        for (std::size_t c = k + 1u; c < m; ++c) s -= a[k][c] * x[c];
        x[k] = s / a[k][k];
    }
    const Precond pres[3] = {Precond::None, Precond::Jacobi, Precond::MIC0};
    for (Precond pre : pres) {
        PcgOptions opt;
        opt.tolerance = 1e-13;
        opt.precond = pre;
        Grid2<double> p;
        const SolveStats s = solve_pcg(sys, p, opt);
        CHECK(s.converged);
        // In exact arithmetic CG ends within one iteration per unknown.
        CHECK(s.iterations <= unknowns);
        double diff = 0.0, scale = 0.0;
        for (std::size_t k = 0; k < m; ++k) {
            diff = std::fmax(diff, std::fabs(p.data()[k] - x[k]));
            scale = std::fmax(scale, std::fabs(x[k]));
        }
        CHECK(scale > 1e-3);
        CHECK(diff < 1e-10 * scale);
    }
}

// CG iterations grow like the grid width n; MIC(0) is expected to grow
// like sqrt(n) and to need far fewer.
TEST(pressure_mic0_cuts_iterations) {
    const int cg64 = iterations(64, Precond::None);
    const int jac64 = iterations(64, Precond::Jacobi);
    const int mic32 = iterations(32, Precond::MIC0);
    const int mic64 = iterations(64, Precond::MIC0);
    const int mic128 = iterations(128, Precond::MIC0);
    const int cg128 = iterations(128, Precond::None);
    std::printf("  CG 64: %d, 128: %d; Jacobi 64: %d; MIC(0) 32/64/128: %d/%d/%d\n", cg64, cg128,
                jac64, mic32, mic64, mic128);
    CHECK(mic64 * 4 < cg64);
    CHECK(mic128 * 5 < cg128);
    CHECK(mic64 <= 60);
    CHECK(mic128 <= 100);
    // Doubling n: CG close to doubles, MIC(0) grows more slowly.
    CHECK(cg128 * 10 > cg64 * 18);
    CHECK(mic128 * 10 < mic64 * 19);
    CHECK(mic64 * 10 < mic32 * 19);
}

TEST(pressure_zero_right_hand_side_needs_no_iterations) {
    Sim sim = random_tank(16, false, 1);
    sim.grid.u.fill(0.0);
    sim.grid.v.fill(0.0);
    sim.project(0.01);
    CHECK(sim.stats.pcg_iterations == 0);
    CHECK(sim.stats.pcg_converged);
    CHECK(sim.stats.max_divergence == 0.0);
}

// A closed box full of fluid gives a singular (pure Neumann) system; the
// right-hand side is compatible, so PCG still converges.
TEST(pressure_closed_box_converges) {
    GridSolver g(40, 40, 1.0 / 40.0, 0.0);
    Rng rng(4);
    for (int j = 0; j < 40; ++j) {
        for (int i = 1; i < 40; ++i) g.vel.u(i, j) = rng.uniform() - 0.5;
    }
    for (int j = 1; j < 40; ++j) {
        for (int i = 0; i < 40; ++i) g.vel.v(i, j) = rng.uniform() - 0.5;
    }
    g.pcg.tolerance = 1e-10;
    g.step(0.0005);
    std::printf("  closed box: %d iterations, divergence %.3e\n", g.last_solve.iterations,
                g.max_divergence_after);
    CHECK(g.last_solve.converged);
    CHECK(g.max_divergence_after < 1e-7);
}

// With tau = 1 the modified factorisation keeps the row sums of the matrix,
// so L L^T applied to a constant vector equals A applied to it. A system
// whose solution is constant is therefore solved by the first search
// direction.
TEST(pressure_mic0_with_full_modification_is_exact_on_constants) {
    Sim sim = random_tank(24, false, 3);
    PressureSystem sys;
    build_pressure_system(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid, 1.0, sys);
    Grid2<double> ones(24, 24, 0.0);
    for (std::size_t k = 0; k < ones.data().size(); ++k) {
        if (sys.diag.data()[k] != 0.0) ones.data()[k] = 1.0;
    }
    apply_system(sys, ones, sys.rhs);
    PcgOptions opt;
    opt.tolerance = 1e-12;
    opt.mic_tau = 1.0;
    Grid2<double> p;
    const SolveStats s = solve_pcg(sys, p, opt);
    double worst = 0.0;
    for (std::size_t k = 0; k < p.data().size(); ++k) {
        worst = std::fmax(worst, std::fabs(p.data()[k] - ones.data()[k]));
    }
    std::printf("  %d iteration(s), max error %.3e\n", s.iterations, worst);
    CHECK(s.converged);
    CHECK(s.iterations == 1);
    CHECK(worst < 1e-11);
    // The default tau = 0.97 gives up that property on purpose.
    opt.mic_tau = 0.97;
    CHECK(solve_pcg(sys, p, opt).iterations > 1);
}

// The iteration count of MIC(0) depends on tau: plain incomplete Cholesky
// (tau = 0) needs clearly more than the default, and on a fine grid a tau
// closer to 1 needs fewer still.
TEST(pressure_mic0_tau_orders_the_iteration_counts) {
    Sim sim = random_tank(192, false, 11);
    PressureSystem sys;
    build_pressure_system(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid, 1.0, sys);
    PcgOptions opt;
    Grid2<double> p;
    opt.mic_tau = 0.0;
    const SolveStats ic = solve_pcg(sys, p, opt);
    opt.mic_tau = 0.97;
    const SolveStats mic = solve_pcg(sys, p, opt);
    opt.mic_tau = 0.999;
    const SolveStats near_one = solve_pcg(sys, p, opt);
    std::printf("  192 x 192: tau 0 -> %d, tau 0.97 -> %d, tau 0.999 -> %d iterations\n",
                ic.iterations, mic.iterations, near_one.iterations);
    CHECK(ic.converged && mic.converged && near_one.converged);
    CHECK(mic.iterations * 3 < ic.iterations * 2);
    CHECK(near_one.iterations * 5 < mic.iterations * 4);
}
