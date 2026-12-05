// Measures particle throughput per method and PCG iteration counts per grid
// size. Prints Markdown tables; timings depend on the machine.
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>

#include "millrace/pressure.hpp"
#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"

using namespace millrace;

namespace {

double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

void throughput() {
    std::printf("| grid | particles | method | steps | ms / step | particle-steps / s | mean PCG iterations |\n");
    std::printf("|---|---|---|---|---|---|---|\n");
    const int sizes[3] = {100, 200, 400};
    const Method methods[3] = {Method::PIC, Method::FLIP, Method::APIC};
    const char* names[3] = {"PIC", "FLIP", "APIC"};
    for (int size : sizes) {
        for (int m = 0; m < 3; ++m) {
            SceneOptions opt;
            opt.name = "dam";
            opt.nx = size;
            opt.method = methods[m];
            Sim sim = make_scene(opt);
            const int steps = 60;
            long iterations = 0;
            const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
            for (int s = 0; s < steps; ++s) {
                sim.step(0.2 * sim.cfg.dx);
                iterations += sim.stats.pcg_iterations;
            }
            const double t = seconds_since(t0);
            std::printf("| %d x %d | %zu | %s | %d | %.2f | %.2e | %.1f |\n", sim.cfg.nx, sim.cfg.ny,
                        sim.particles.size(), names[m], steps, 1000.0 * t / steps,
                        static_cast<double>(sim.particles.size()) * steps / t,
                        static_cast<double>(iterations) / steps);
        }
    }
}

int solve(int n, Precond pre, double tau, double& ms) {
    SimConfig cfg;
    cfg.nx = n;
    cfg.ny = n;
    cfg.dx = 1.0 / static_cast<double>(n);
    Sim sim(cfg);
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < n; ++i) sim.liquid_phi(i, j) = (j + 0.5) * cfg.dx - 0.8031;
    }
    Rng rng(11);
    for (std::size_t k = 0; k < sim.grid.u.data().size(); ++k) sim.grid.u.data()[k] = rng.uniform() - 0.5;
    for (std::size_t k = 0; k < sim.grid.v.data().size(); ++k) sim.grid.v.data()[k] = rng.uniform() - 0.5;
    PressureSystem sys;
    build_pressure_system(sim.liquid_phi, sim.weight_u, sim.weight_v, sim.grid, 1.0, sys);
    PcgOptions opt;
    opt.tolerance = 1e-8;
    opt.max_iterations = 20000;
    opt.precond = pre;
    opt.mic_tau = tau;
    Grid2<double> p;
    const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    const SolveStats s = solve_pcg(sys, p, opt);
    ms = 1000.0 * seconds_since(t0);
    return s.converged ? s.iterations : -1;
}

double exponent(int first, int last) {
    return std::log(static_cast<double>(last) / first) / std::log(512.0 / 32.0);
}

void pcg_scaling() {
    std::printf("\n| grid | unknowns (about) | CG | Jacobi | MIC(0) tau 0.97 | ms | MIC(0) tau 0.999 |\n");
    std::printf("|---|---|---|---|---|---|---|\n");
    const int sizes[5] = {32, 64, 128, 256, 512};
    int first = 0, last = 0, first_hi = 0, last_hi = 0;
    for (int n : sizes) {
        double ms = 0.0, unused = 0.0;
        const int cg = solve(n, Precond::None, 0.97, unused);
        const int jac = solve(n, Precond::Jacobi, 0.97, unused);
        const int mic = solve(n, Precond::MIC0, 0.97, ms);
        const int mic_hi = solve(n, Precond::MIC0, 0.999, unused);
        if (n == 32) {
            first = mic;
            first_hi = mic_hi;
        }
        last = mic;
        last_hi = mic_hi;
        std::printf("| %d x %d | %d | %d | %d | %d | %.2f | %d |\n", n, n, n * n * 4 / 5, cg, jac, mic,
                    ms, mic_hi);
    }
    std::printf("\nMIC(0) iterations grow like n^%.2f with tau = 0.97 and n^%.2f with tau = 0.999 "
                "over this range (CG: about n^1).\n",
                exponent(first, last), exponent(first_hi, last_hi));
}

}  // namespace

int main() {
    throughput();
    pcg_scaling();
    return 0;
}
