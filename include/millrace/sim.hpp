// Hybrid particle-grid liquid solver: PIC, FLIP (with a PIC blend) and APIC
// transfers on a MAC grid, with a free surface and solid boundaries.
#pragma once

#include <cstddef>
#include <vector>

#include "millrace/grid.hpp"
#include "millrace/pressure.hpp"
#include "millrace/rng.hpp"
#include "millrace/solid.hpp"

namespace millrace {

enum class Method { PIC, FLIP, APIC };

struct SimConfig {
    int nx = 64;
    int ny = 64;
    double dx = 1.0 / 64.0;
    Method method = Method::FLIP;
    double flip_blend = 0.95;  // FLIP share of the PIC/FLIP blend
    double gx = 0.0;
    double gy = -9.81;
    double rho = 1.0;
    bool free_surface = true;  // false: every cell is liquid
    PcgOptions pcg;
    int extrapolation_layers = 4;
};

struct Particles {
    std::vector<double> x, y, vx, vy;
    // APIC affine matrix: rows are the gradients of u and of v.
    std::vector<double> cxx, cxy, cyx, cyy;

    std::size_t size() const { return x.size(); }
    void push(double px, double py);
};

struct StepStats {
    int pcg_iterations = 0;
    bool pcg_converged = true;
    int active_cells = 0;
    double max_divergence = 0.0;  // after projection, 1/s
};

class Sim {
public:
    explicit Sim(const SimConfig& config);

    void set_solids(const std::vector<SolidShape>& shapes);

    // Seed 2 x 2 jittered particles per cell inside a region. jitter in [0, 1].
    void fill_rect(double x0, double y0, double x1, double y1, Rng& rng, double jitter = 1.0);
    void fill_disk(double cx, double cy, double r, Rng& rng, double jitter = 1.0);

    // One full step of length dt.
    void step(double dt);
    // Advance by `duration` using CFL-limited substeps; returns the count.
    // At most 10000 substeps are taken, so split long spans into frames.
    int advance(double duration, double cfl = 0.9);

    // Pull particle velocities inside a disc towards (vx, vy).
    void stir(double x, double y, double radius, double vx, double vy, double strength);

    // The stages of a step, public so tests can exercise them in isolation.
    void particles_to_grid();
    void update_liquid_phi();
    void project(double dt);
    void grid_to_particles();
    void advect_particles(double dt);

    double width() const { return static_cast<double>(cfg.nx) * cfg.dx; }
    double height() const { return static_cast<double>(cfg.ny) * cfg.dx; }
    double particle_mass() const { return cfg.rho * cfg.dx * cfg.dx / 4.0; }
    double kinetic_energy() const;
    double angular_momentum(double cx, double cy) const;  // particle part only
    double max_speed() const;                             // largest |component|
    double front_x() const;                               // rightmost particle

    SimConfig cfg;
    Particles particles;
    MacGrid grid;
    Grid2<double> solid_phi;   // nodes
    Grid2<double> weight_u;    // open fraction of u faces
    Grid2<double> weight_v;
    Grid2<double> liquid_phi;  // cell centres, negative in liquid
    Grid2<double> pressure;
    Grid2<int> valid_u;
    Grid2<int> valid_v;
    StepStats stats;
    double time = 0.0;

private:
    template <class Inside>
    void seed(Rng& rng, double jitter, Inside inside);
    void constrain_solid_faces();

    bool has_shapes_ = false;
    Grid2<double> old_u_;
    Grid2<double> old_v_;
    Grid2<int> mask_u_;
    Grid2<int> mask_v_;
    Grid2<double> sum_u_;
    Grid2<double> sum_v_;
    Grid2<double> new_u_;
    Grid2<double> new_v_;
    PressureSystem system_;
};

}  // namespace millrace
