// millrace command-line tool: runs a scene headless, writes frames and metrics.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "millrace/image.hpp"
#include "millrace/scenes.hpp"
#include "millrace/sim.hpp"

namespace {

struct Options {
    millrace::SceneOptions scene;
    int frames = 60;
    double frame_dt = 1.0 / 60.0;
    double fixed_dt = 0.0;  // > 0: one step of this size per frame
    double cfl = 0.9;
    int scale = 8;
    int every = 1;
    std::string out_dir;
    std::string format = "png";
    std::string csv_path;
    std::string state_path;
};

void usage() {
    std::fputs(
        "usage: millrace [options]\n"
        "  --scene NAME     dam | obstacle | tank | disk | taylor | parity (default dam)\n"
        "  --method NAME    pic | flip | apic (default flip)\n"
        "  --blend X        FLIP share of the PIC/FLIP blend, 0..1 (default 0.95)\n"
        "  --nx N           cells across the domain (default 100)\n"
        "  --seed N         seed of the particle jitter (default 1)\n"
        "  --frames N       number of frames (default 60)\n"
        "  --frame-dt T     time per frame, CFL sub-stepped (default 1/60)\n"
        "  --fixed-dt T     take exactly one step of T per frame instead\n"
        "  --cfl X          CFL number for sub-stepping (default 0.9)\n"
        "  --out DIR        write frame images into an existing directory\n"
        "  --format F       png | ppm (default png)\n"
        "  --scale N        pixels per cell (default 8)\n"
        "  --every N        write every Nth frame (default 1)\n"
        "  --csv FILE       write per-frame metrics\n"
        "  --state FILE     write the final particle state (full precision)\n",
        stderr);
}

bool parse(int argc, char** argv, Options& o) {
    for (int k = 1; k < argc; ++k) {
        const std::string a = argv[k];
        if (a == "--help" || a == "-h") return false;
        if (k + 1 >= argc) {
            std::fprintf(stderr, "millrace: missing value for %s\n", a.c_str());
            return false;
        }
        const std::string v = argv[++k];
        if (a == "--scene") {
            o.scene.name = v;
        } else if (a == "--method") {
            if (v == "pic") o.scene.method = millrace::Method::PIC;
            else if (v == "flip") o.scene.method = millrace::Method::FLIP;
            else if (v == "apic") o.scene.method = millrace::Method::APIC;
            else {
                std::fprintf(stderr, "millrace: unknown method %s\n", v.c_str());
                return false;
            }
        } else if (a == "--blend") {
            o.scene.flip_blend = std::atof(v.c_str());
        } else if (a == "--nx") {
            o.scene.nx = std::atoi(v.c_str());
        } else if (a == "--seed") {
            o.scene.seed = static_cast<std::uint32_t>(std::strtoul(v.c_str(), nullptr, 10));
        } else if (a == "--frames") {
            o.frames = std::atoi(v.c_str());
        } else if (a == "--frame-dt") {
            o.frame_dt = std::atof(v.c_str());
        } else if (a == "--fixed-dt") {
            o.fixed_dt = std::atof(v.c_str());
        } else if (a == "--cfl") {
            o.cfl = std::atof(v.c_str());
        } else if (a == "--out") {
            o.out_dir = v;
        } else if (a == "--format") {
            o.format = v;
        } else if (a == "--scale") {
            o.scale = std::atoi(v.c_str());
        } else if (a == "--every") {
            o.every = std::atoi(v.c_str());
        } else if (a == "--csv") {
            o.csv_path = v;
        } else if (a == "--state") {
            o.state_path = v;
        } else {
            std::fprintf(stderr, "millrace: unknown option %s\n", a.c_str());
            return false;
        }
    }
    if (!millrace::scene_exists(o.scene.name)) {
        std::fprintf(stderr, "millrace: unknown scene %s\n", o.scene.name.c_str());
        return false;
    }
    if (o.format != "png" && o.format != "ppm") {
        std::fprintf(stderr, "millrace: unknown format %s\n", o.format.c_str());
        return false;
    }
    if (o.scene.nx < 8 || o.scene.nx > 2048 || o.frames < 0 || o.scale < 1 || o.scale > 64 ||
        o.every < 1 || !(o.frame_dt > 0.0) || !(o.fixed_dt >= 0.0) || !(o.cfl > 0.0) ||
        !(o.scene.flip_blend >= 0.0 && o.scene.flip_blend <= 1.0)) {
        std::fputs("millrace: option out of range\n", stderr);
        return false;
    }
    if (!o.out_dir.empty() && o.scene.nx * o.scale > 8192) {
        std::fputs("millrace: frames wider than 8192 pixels; lower --nx or --scale\n", stderr);
        return false;
    }
    return true;
}

std::string frame_name(const Options& o, int frame) {
    const std::string digits = std::to_string(frame);
    std::string name = o.out_dir;
    name += "/frame_";
    for (std::size_t k = digits.size(); k < 4u; ++k) name += '0';
    name += digits;
    name += '.';
    name += o.format;
    return name;
}

bool write_frame(const Options& o, const millrace::Sim& sim, int frame) {
    const millrace::Image img = millrace::render(sim, o.scale, 4.0);
    const std::string path = frame_name(o, frame);
    const bool ok = millrace::write_file(
        path, o.format == "png" ? millrace::encode_png(img) : millrace::encode_ppm(img));
    if (!ok) std::fprintf(stderr, "millrace: cannot write %s\n", path.c_str());
    return ok;
}

void write_metrics(std::FILE* csv, const millrace::Sim& sim, int frame, int substeps) {
    const double am = sim.angular_momentum(0.5 * sim.width(), 0.5 * sim.height());
    std::fprintf(csv, "%d,%.9g,%d,%zu,%.9g,%.9g,%.9g,%.9g,%d,%d,%.3e\n", frame, sim.time,
                 substeps, sim.particles.size(), sim.kinetic_energy(), sim.max_speed(),
                 sim.front_x(), am, sim.stats.pcg_iterations, sim.stats.active_cells,
                 sim.stats.max_divergence);
}

}  // namespace

int main(int argc, char** argv) {
    Options o;
    if (!parse(argc, argv, o)) {
        usage();
        return 2;
    }
    millrace::Sim sim = millrace::make_scene(o.scene);

    std::FILE* csv = nullptr;
    if (!o.csv_path.empty()) {
        csv = std::fopen(o.csv_path.c_str(), "w");
        if (csv == nullptr) {
            std::fprintf(stderr, "millrace: cannot write %s\n", o.csv_path.c_str());
            return 1;
        }
        std::fputs("frame,time,substeps,particles,kinetic_energy,max_speed,front_x,"
                   "angular_momentum,pcg_iterations,active_cells,max_divergence\n",
                   csv);
        write_metrics(csv, sim, 0, 0);
    }
    bool ok = true;
    if (!o.out_dir.empty()) ok = write_frame(o, sim, 0);

    for (int frame = 1; ok && frame <= o.frames; ++frame) {
        millrace::scene_pre_step(o.scene.name, sim, frame - 1);
        int substeps = 1;
        if (o.fixed_dt > 0.0) {
            sim.step(o.fixed_dt);
        } else {
            substeps = sim.advance(o.frame_dt, o.cfl);
        }
        if (csv != nullptr) write_metrics(csv, sim, frame, substeps);
        if (!o.out_dir.empty() && frame % o.every == 0) ok = write_frame(o, sim, frame);
    }
    if (csv != nullptr && std::fclose(csv) != 0) ok = false;

    if (ok && !o.state_path.empty()) {
        std::FILE* f = std::fopen(o.state_path.c_str(), "w");
        if (f == nullptr) {
            std::fprintf(stderr, "millrace: cannot write %s\n", o.state_path.c_str());
            return 1;
        }
        std::fprintf(f, "%zu\n", sim.particles.size());
        for (std::size_t p = 0; p < sim.particles.size(); ++p) {
            std::fprintf(f, "%.17g %.17g %.17g %.17g\n", sim.particles.x[p], sim.particles.y[p],
                         sim.particles.vx[p], sim.particles.vy[p]);
        }
        if (std::fclose(f) != 0) ok = false;
    }
    std::fprintf(stderr, "millrace: %s, %zu particles, %d frames, t = %.4f\n",
                 o.scene.name.c_str(), sim.particles.size(), o.frames, sim.time);
    return ok ? 0 : 1;
}
