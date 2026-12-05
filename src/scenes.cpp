#include "millrace/scenes.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace millrace {

namespace {

const double kPi = 3.14159265358979323846;

SimConfig base_config(const SceneOptions& opt, double width, double height) {
    SimConfig cfg;
    cfg.nx = opt.nx;
    cfg.dx = width / static_cast<double>(opt.nx);
    cfg.ny = static_cast<int>(height / cfg.dx + 0.5);
    cfg.method = opt.method;
    cfg.flip_blend = opt.flip_blend;
    return cfg;
}

}  // namespace

bool scene_exists(const std::string& name) {
    return name == "dam" || name == "obstacle" || name == "tank" || name == "disk" ||
           name == "taylor" || name == "parity";
}

Sim make_scene(const SceneOptions& opt) {
    Rng rng(opt.seed);
    if (opt.name == "tank") {
        Sim sim(base_config(opt, 2.0, 1.0));
        sim.fill_rect(0.0, 0.0, 2.0, 0.6, rng);
        return sim;
    }
    if (opt.name == "disk") {
        // A round drum full of liquid in rigid rotation, zero gravity. The
        // free-slip wall exerts no torque, so the rotation should persist.
        SimConfig cfg = base_config(opt, 1.0, 1.0);
        cfg.gy = 0.0;
        cfg.free_surface = false;
        Sim sim(cfg);
        std::vector<SolidShape> shapes;
        SolidShape drum;
        drum.kind = SolidShape::CircleContainer;
        drum.cx = 0.5;
        drum.cy = 0.5;
        drum.r = 0.42;
        shapes.push_back(drum);
        sim.set_solids(shapes);
        sim.fill_disk(0.5, 0.5, 0.42, rng);
        const double omega = 2.0;
        for (std::size_t p = 0; p < sim.particles.size(); ++p) {
            sim.particles.vx[p] = -omega * (sim.particles.y[p] - 0.5);
            sim.particles.vy[p] = omega * (sim.particles.x[p] - 0.5);
            sim.particles.cxy[p] = -omega;
            sim.particles.cyx[p] = omega;
        }
        return sim;
    }
    if (opt.name == "taylor") {
        // Taylor-Green vortex filling a pi x pi box, no free surface.
        SimConfig cfg = base_config(opt, kPi, kPi);
        cfg.gy = 0.0;
        cfg.free_surface = false;
        Sim sim(cfg);
        sim.fill_rect(0.0, 0.0, 4.0, 4.0, rng);
        for (std::size_t p = 0; p < sim.particles.size(); ++p) {
            const double sx = std::sin(sim.particles.x[p]);
            const double cx = std::cos(sim.particles.x[p]);
            const double sy = std::sin(sim.particles.y[p]);
            const double cy = std::cos(sim.particles.y[p]);
            sim.particles.vx[p] = sx * cy;
            sim.particles.vy[p] = -cx * sy;
            sim.particles.cxx[p] = cx * cy;
            sim.particles.cxy[p] = -sx * sy;
            sim.particles.cyx[p] = sx * sy;
            sim.particles.cyy[p] = -cx * cy;
        }
        return sim;
    }
    // dam, obstacle and parity share the same column of liquid.
    Sim sim(base_config(opt, 5.0, 2.5));
    if (opt.name == "obstacle" || opt.name == "parity") {
        std::vector<SolidShape> shapes;
        SolidShape post;
        post.kind = SolidShape::CircleObstacle;
        post.cx = 2.6;
        post.cy = 0.0;
        post.r = 0.45;
        shapes.push_back(post);
        sim.set_solids(shapes);
    }
    sim.fill_rect(0.0, 0.0, 1.0, 2.0, rng);
    return sim;
}

void scene_pre_step(const std::string& name, Sim& sim, int step_index) {
    if (name != "parity") return;
    if (step_index < 20 || step_index >= 40) return;
    const double x = 0.5 + 0.05 * static_cast<double>(step_index - 20);
    sim.stir(x, 0.6, 0.5, 3.0, 2.0, 0.5);
}

}  // namespace millrace
