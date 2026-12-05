#include "millrace/sim.hpp"

#include <cmath>
#include <cstddef>

namespace millrace {

namespace {

// Particle radius used for the level set, in cells (slightly over sqrt(2)/2
// so a 2 x 2 seeded cell is covered).
const double kParticleRadius = 0.72125;

// advance() never takes more sub-steps than this for one call.
const double kMaxSubsteps = 10000.0;

}  // namespace

void Particles::push(double px, double py) {
    x.push_back(px);
    y.push_back(py);
    vx.push_back(0.0);
    vy.push_back(0.0);
    cxx.push_back(0.0);
    cxy.push_back(0.0);
    cyx.push_back(0.0);
    cyy.push_back(0.0);
}

Sim::Sim(const SimConfig& config)
    : cfg(config),
      grid(config.nx, config.ny, config.dx),
      liquid_phi(config.nx, config.ny, 1.0),
      pressure(config.nx, config.ny, 0.0),
      valid_u(config.nx + 1, config.ny, 0),
      valid_v(config.nx, config.ny + 1, 0),
      old_u_(config.nx + 1, config.ny, 0.0),
      old_v_(config.nx, config.ny + 1, 0.0),
      sum_u_(config.nx + 1, config.ny, 0.0),
      sum_v_(config.nx, config.ny + 1, 0.0) {
    set_solids(std::vector<SolidShape>());
}

void Sim::set_solids(const std::vector<SolidShape>& shapes) {
    has_shapes_ = !shapes.empty();
    solid_phi = make_solid_phi(cfg.nx, cfg.ny, cfg.dx, shapes);
    compute_face_weights(solid_phi, weight_u, weight_v);
}

template <class Inside>
void Sim::seed(Rng& rng, double jitter, Inside inside) {
    const double dx = cfg.dx;
    for (int j = 0; j < cfg.ny; ++j) {
        for (int i = 0; i < cfg.nx; ++i) {
            for (int b = 0; b < 2; ++b) {
                for (int a = 0; a < 2; ++a) {
                    const double rx = rng.uniform();
                    const double ry = rng.uniform();
                    const double ox = (static_cast<double>(a) + 0.5 + jitter * (rx - 0.5)) * 0.5;
                    const double oy = (static_cast<double>(b) + 0.5 + jitter * (ry - 0.5)) * 0.5;
                    const double x = (static_cast<double>(i) + ox) * dx;
                    const double y = (static_cast<double>(j) + oy) * dx;
                    if (!inside(x, y)) continue;
                    if (!(sample_nodes(solid_phi, dx, x, y) > 0.0)) continue;
                    particles.push(x, y);
                }
            }
        }
    }
}

void Sim::fill_rect(double x0, double y0, double x1, double y1, Rng& rng, double jitter) {
    seed(rng, jitter, [=](double x, double y) { return x >= x0 && x < x1 && y >= y0 && y < y1; });
}

void Sim::fill_disk(double cx, double cy, double r, Rng& rng, double jitter) {
    seed(rng, jitter, [=](double x, double y) {
        const double ex = x - cx;
        const double ey = y - cy;
        return ex * ex + ey * ey < r * r;
    });
}

void Sim::particles_to_grid() {
    const double dx = cfg.dx;
    const bool apic = cfg.method == Method::APIC;
    grid.u.fill(0.0);
    grid.v.fill(0.0);
    sum_u_.fill(0.0);
    sum_v_.fill(0.0);
    const std::size_t n = particles.size();
    for (std::size_t p = 0; p < n; ++p) {
        const double x = particles.x[p];
        const double y = particles.y[p];
        {
            const Cell cx = locate(x / dx, cfg.nx + 1);
            const Cell cy = locate(y / dx - 0.5, cfg.ny);
            for (int b = 0; b < 2; ++b) {
                for (int a = 0; a < 2; ++a) {
                    const double w = (a ? cx.f : 1.0 - cx.f) * (b ? cy.f : 1.0 - cy.f);
                    double val = particles.vx[p];
                    if (apic) {
                        const double ox = static_cast<double>(cx.i + a) * dx - x;
                        const double oy = (static_cast<double>(cy.i + b) + 0.5) * dx - y;
                        val += particles.cxx[p] * ox + particles.cxy[p] * oy;
                    }
                    grid.u(cx.i + a, cy.i + b) += w * val;
                    sum_u_(cx.i + a, cy.i + b) += w;
                }
            }
        }
        {
            const Cell cx = locate(x / dx - 0.5, cfg.nx);
            const Cell cy = locate(y / dx, cfg.ny + 1);
            for (int b = 0; b < 2; ++b) {
                for (int a = 0; a < 2; ++a) {
                    const double w = (a ? cx.f : 1.0 - cx.f) * (b ? cy.f : 1.0 - cy.f);
                    double val = particles.vy[p];
                    if (apic) {
                        const double ox = (static_cast<double>(cx.i + a) + 0.5) * dx - x;
                        const double oy = static_cast<double>(cy.i + b) * dx - y;
                        val += particles.cyx[p] * ox + particles.cyy[p] * oy;
                    }
                    grid.v(cx.i + a, cy.i + b) += w * val;
                    sum_v_(cx.i + a, cy.i + b) += w;
                }
            }
        }
    }
    for (std::size_t k = 0; k < grid.u.data().size(); ++k) {
        const double w = sum_u_.data()[k];
        valid_u.data()[k] = w > 0.0 ? 1 : 0;
        grid.u.data()[k] = w > 0.0 ? grid.u.data()[k] / w : 0.0;
    }
    for (std::size_t k = 0; k < grid.v.data().size(); ++k) {
        const double w = sum_v_.data()[k];
        valid_v.data()[k] = w > 0.0 ? 1 : 0;
        grid.v.data()[k] = w > 0.0 ? grid.v.data()[k] / w : 0.0;
    }
}

void Sim::update_liquid_phi() {
    const double dx = cfg.dx;
    if (!cfg.free_surface) {
        liquid_phi.fill(-0.5 * dx);
        return;
    }
    const double radius = kParticleRadius * dx;
    liquid_phi.fill(3.0 * dx);
    const std::size_t n = particles.size();
    for (std::size_t p = 0; p < n; ++p) {
        const double x = particles.x[p];
        const double y = particles.y[p];
        // Positions are kept inside the box; this only skips NaN.
        if (!(x >= 0.0 && x <= width() && y >= 0.0 && y <= height())) continue;
        const int ci = static_cast<int>(x / dx);
        const int cj = static_cast<int>(y / dx);
        for (int j = cj - 2; j <= cj + 2; ++j) {
            for (int i = ci - 2; i <= ci + 2; ++i) {
                if (!liquid_phi.inside(i, j)) continue;
                const double ex = (static_cast<double>(i) + 0.5) * dx - x;
                const double ey = (static_cast<double>(j) + 0.5) * dx - y;
                const double d = std::sqrt(ex * ex + ey * ey) - radius;
                if (d < liquid_phi(i, j)) liquid_phi(i, j) = d;
            }
        }
    }
    if (!has_shapes_) return;
    // Cells whose centre is inside a solid count as liquid when liquid is
    // next to them, so the surface does not peel off cut cells.
    for (int j = 0; j < cfg.ny; ++j) {
        for (int i = 0; i < cfg.nx; ++i) {
            if (!(liquid_phi(i, j) < 0.5 * dx)) continue;
            const double s = 0.25 * (solid_phi(i, j) + solid_phi(i + 1, j) + solid_phi(i, j + 1) +
                                     solid_phi(i + 1, j + 1));
            if (s < 0.0) liquid_phi(i, j) = -0.5 * dx;
        }
    }
}

// Faces that are completely closed take no part in the projection, but
// particles next to a wall interpolate from them. On the box boundary the
// face normal is the wall normal, so the value is zero. Inside a shape only
// the part of the (extrapolated) velocity that points into the solid is
// removed: the tangential part stays, which keeps the wall free-slip, and
// flow may leave the wall.
void Sim::constrain_solid_faces() {
    const int nx = cfg.nx;
    const int ny = cfg.ny;
    for (int j = 0; j < ny; ++j) {
        grid.u(0, j) = 0.0;
        grid.u(nx, j) = 0.0;
    }
    for (int i = 0; i < nx; ++i) {
        grid.v(i, 0) = 0.0;
        grid.v(i, ny) = 0.0;
    }
    if (!has_shapes_) return;
    const double dx = cfg.dx;
    const double h = 0.5 * dx;
    // Both loops read the unmodified field and write into copies.
    new_u_ = grid.u;
    new_v_ = grid.v;
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx; ++i) {
            if (weight_u(i, j) > 0.0) continue;
            const double x = static_cast<double>(i) * dx;
            const double y = (static_cast<double>(j) + 0.5) * dx;
            const double gx = sample_nodes(solid_phi, dx, x + h, y) -
                              sample_nodes(solid_phi, dx, x - h, y);
            const double gy = sample_nodes(solid_phi, dx, x, y + h) -
                              sample_nodes(solid_phi, dx, x, y - h);
            const double len2 = gx * gx + gy * gy;
            if (!(len2 > 0.0)) {
                new_u_(i, j) = 0.0;
                continue;
            }
            const double uu = grid.u(i, j);
            const double vv = grid.sample_v(x, y);
            const double into = uu * gx + vv * gy;
            if (into < 0.0) new_u_(i, j) = uu - into * gx / len2;
        }
    }
    for (int j = 1; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (weight_v(i, j) > 0.0) continue;
            const double x = (static_cast<double>(i) + 0.5) * dx;
            const double y = static_cast<double>(j) * dx;
            const double gx = sample_nodes(solid_phi, dx, x + h, y) -
                              sample_nodes(solid_phi, dx, x - h, y);
            const double gy = sample_nodes(solid_phi, dx, x, y + h) -
                              sample_nodes(solid_phi, dx, x, y - h);
            const double len2 = gx * gx + gy * gy;
            if (!(len2 > 0.0)) {
                new_v_(i, j) = 0.0;
                continue;
            }
            const double uu = grid.sample_u(x, y);
            const double vv = grid.v(i, j);
            const double into = uu * gx + vv * gy;
            if (into < 0.0) new_v_(i, j) = vv - into * gy / len2;
        }
    }
    grid.u = new_u_;
    grid.v = new_v_;
}

void Sim::project(double dt) {
    const double scale = dt / (cfg.rho * cfg.dx * cfg.dx);
    build_pressure_system(liquid_phi, weight_u, weight_v, grid, scale, system_);
    const SolveStats s = solve_pcg(system_, pressure, cfg.pcg);
    subtract_pressure_gradient(liquid_phi, weight_u, weight_v, pressure, dt / cfg.rho, grid,
                               valid_u, valid_v);
    stats.pcg_iterations = s.iterations;
    stats.pcg_converged = s.converged;
    stats.active_cells = system_.active;
    stats.max_divergence = max_divergence(liquid_phi, weight_u, weight_v, grid);
    extrapolate(grid.u, valid_u, cfg.extrapolation_layers);
    extrapolate(grid.v, valid_v, cfg.extrapolation_layers);
    constrain_solid_faces();
}

void Sim::grid_to_particles() {
    const double dx = cfg.dx;
    const bool flip = cfg.method == Method::FLIP;
    const bool apic = cfg.method == Method::APIC;
    const double blend = cfg.flip_blend;
    const std::size_t n = particles.size();
    for (std::size_t p = 0; p < n; ++p) {
        const double x = particles.x[p];
        const double y = particles.y[p];
        {
            const Cell cx = locate(x / dx, cfg.nx + 1);
            const Cell cy = locate(y / dx - 0.5, cfg.ny);
            const double f00 = grid.u(cx.i, cy.i);
            const double f10 = grid.u(cx.i + 1, cy.i);
            const double f01 = grid.u(cx.i, cy.i + 1);
            const double f11 = grid.u(cx.i + 1, cy.i + 1);
            const double lo = f00 * (1.0 - cx.f) + f10 * cx.f;
            const double hi = f01 * (1.0 - cx.f) + f11 * cx.f;
            const double pic = lo * (1.0 - cy.f) + hi * cy.f;
            if (flip) {
                const double g00 = old_u_(cx.i, cy.i);
                const double g10 = old_u_(cx.i + 1, cy.i);
                const double g01 = old_u_(cx.i, cy.i + 1);
                const double g11 = old_u_(cx.i + 1, cy.i + 1);
                const double olo = g00 * (1.0 - cx.f) + g10 * cx.f;
                const double ohi = g01 * (1.0 - cx.f) + g11 * cx.f;
                const double old = olo * (1.0 - cy.f) + ohi * cy.f;
                particles.vx[p] = blend * (particles.vx[p] + (pic - old)) + (1.0 - blend) * pic;
            } else {
                particles.vx[p] = pic;
            }
            if (apic) {
                particles.cxx[p] = ((f10 - f00) * (1.0 - cy.f) + (f11 - f01) * cy.f) / dx;
                particles.cxy[p] = ((f01 - f00) * (1.0 - cx.f) + (f11 - f10) * cx.f) / dx;
            }
        }
        {
            const Cell cx = locate(x / dx - 0.5, cfg.nx);
            const Cell cy = locate(y / dx, cfg.ny + 1);
            const double f00 = grid.v(cx.i, cy.i);
            const double f10 = grid.v(cx.i + 1, cy.i);
            const double f01 = grid.v(cx.i, cy.i + 1);
            const double f11 = grid.v(cx.i + 1, cy.i + 1);
            const double lo = f00 * (1.0 - cx.f) + f10 * cx.f;
            const double hi = f01 * (1.0 - cx.f) + f11 * cx.f;
            const double pic = lo * (1.0 - cy.f) + hi * cy.f;
            if (flip) {
                const double g00 = old_v_(cx.i, cy.i);
                const double g10 = old_v_(cx.i + 1, cy.i);
                const double g01 = old_v_(cx.i, cy.i + 1);
                const double g11 = old_v_(cx.i + 1, cy.i + 1);
                const double olo = g00 * (1.0 - cx.f) + g10 * cx.f;
                const double ohi = g01 * (1.0 - cx.f) + g11 * cx.f;
                const double old = olo * (1.0 - cy.f) + ohi * cy.f;
                particles.vy[p] = blend * (particles.vy[p] + (pic - old)) + (1.0 - blend) * pic;
            } else {
                particles.vy[p] = pic;
            }
            if (apic) {
                particles.cyx[p] = ((f10 - f00) * (1.0 - cy.f) + (f11 - f01) * cy.f) / dx;
                particles.cyy[p] = ((f01 - f00) * (1.0 - cx.f) + (f11 - f10) * cx.f) / dx;
            }
        }
    }
}

void Sim::advect_particles(double dt) {
    const double dx = cfg.dx;
    const double lo = 0.01 * dx;
    const double xmax = width() - lo;
    const double ymax = height() - lo;
    const std::size_t n = particles.size();
    for (std::size_t p = 0; p < n; ++p) {
        double x = particles.x[p];
        double y = particles.y[p];
        // Midpoint rule through the grid velocity field.
        const double u1 = grid.sample_u(x, y);
        const double v1 = grid.sample_v(x, y);
        const double mx = x + 0.5 * dt * u1;
        const double my = y + 0.5 * dt * v1;
        const double u2 = grid.sample_u(mx, my);
        const double v2 = grid.sample_v(mx, my);
        x += dt * u2;
        y += dt * v2;
        if (has_shapes_) {
            const double phi = sample_nodes(solid_phi, dx, x, y);
            if (phi < 0.0) {
                const double h = 0.5 * dx;
                const double gx = sample_nodes(solid_phi, dx, x + h, y) -
                                  sample_nodes(solid_phi, dx, x - h, y);
                const double gy = sample_nodes(solid_phi, dx, x, y + h) -
                                  sample_nodes(solid_phi, dx, x, y - h);
                const double len = std::sqrt(gx * gx + gy * gy);
                if (len > 0.0) {
                    x -= phi * gx / len;
                    y -= phi * gy / len;
                }
            }
        }
        if (x < lo) x = lo;
        if (x > xmax) x = xmax;
        if (y < lo) y = lo;
        if (y > ymax) y = ymax;
        particles.x[p] = x;
        particles.y[p] = y;
    }
}

void Sim::step(double dt) {
    particles_to_grid();
    // Liquid cells can have faces no particle reached; give those a
    // neighbouring value for the projection, but keep the flags of the faces
    // that really received particle momentum.
    mask_u_ = valid_u;
    mask_v_ = valid_v;
    extrapolate(grid.u, valid_u, 2);
    extrapolate(grid.v, valid_v, 2);
    valid_u = mask_u_;
    valid_v = mask_v_;
    constrain_solid_faces();
    if (cfg.method == Method::FLIP) {
        old_u_ = grid.u;
        old_v_ = grid.v;
    }
    for (std::size_t k = 0; k < grid.u.data().size(); ++k) grid.u.data()[k] += dt * cfg.gx;
    for (std::size_t k = 0; k < grid.v.data().size(); ++k) grid.v.data()[k] += dt * cfg.gy;
    update_liquid_phi();
    project(dt);
    grid_to_particles();
    advect_particles(dt);
    time += dt;
}

int Sim::advance(double duration, double cfl) {
    const double g = std::sqrt(cfg.gx * cfg.gx + cfg.gy * cfg.gy);
    const double min_dt = duration / kMaxSubsteps;
    double remaining = duration;
    int steps = 0;
    while (remaining > 1e-12 * duration) {
        // The gravity term bounds the speed gained during the step itself.
        const double speed = max_speed() + std::sqrt(g * cfg.dx);
        double dt = remaining;
        if (speed > 0.0) {
            const double limit = cfl * cfg.dx / speed;
            if (limit < dt) dt = limit;
        }
        // A blown-up or non-finite speed must not stall the loop.
        if (!(dt >= min_dt)) dt = min_dt < remaining ? min_dt : remaining;
        step(dt);
        remaining -= dt;
        ++steps;
    }
    return steps;
}

void Sim::stir(double x, double y, double radius, double vx, double vy, double strength) {
    const double r2 = radius * radius;
    const std::size_t n = particles.size();
    for (std::size_t p = 0; p < n; ++p) {
        const double ex = particles.x[p] - x;
        const double ey = particles.y[p] - y;
        const double d2 = ex * ex + ey * ey;
        if (!(d2 < r2)) continue;
        const double w = strength * (1.0 - d2 / r2);
        particles.vx[p] += w * (vx - particles.vx[p]);
        particles.vy[p] += w * (vy - particles.vy[p]);
    }
}

double Sim::kinetic_energy() const {
    double s = 0.0;
    for (std::size_t p = 0; p < particles.size(); ++p) {
        s += particles.vx[p] * particles.vx[p] + particles.vy[p] * particles.vy[p];
    }
    return 0.5 * particle_mass() * s;
}

double Sim::angular_momentum(double cx, double cy) const {
    double s = 0.0;
    for (std::size_t p = 0; p < particles.size(); ++p) {
        s += (particles.x[p] - cx) * particles.vy[p] - (particles.y[p] - cy) * particles.vx[p];
    }
    return particle_mass() * s;
}

double Sim::max_speed() const {
    double m = 0.0;
    for (std::size_t p = 0; p < particles.size(); ++p) {
        const double a = particles.vx[p] < 0.0 ? -particles.vx[p] : particles.vx[p];
        const double b = particles.vy[p] < 0.0 ? -particles.vy[p] : particles.vy[p];
        if (a > m) m = a;
        if (b > m) m = b;
    }
    return m;
}

double Sim::front_x() const {
    double m = 0.0;
    for (std::size_t p = 0; p < particles.size(); ++p) {
        if (particles.x[p] > m) m = particles.x[p];
    }
    return m;
}

}  // namespace millrace
