// Named set-ups shared by the command-line tool, the tests and the benchmark.
#pragma once

#include <cstdint>
#include <string>

#include "millrace/sim.hpp"

namespace millrace {

struct SceneOptions {
    std::string name = "dam";  // dam, obstacle, tank, disk, taylor, parity
    int nx = 100;              // cells across; the height follows the scene
    Method method = Method::FLIP;
    double flip_blend = 0.95;
    std::uint32_t seed = 1;
};

bool scene_exists(const std::string& name);

// Dam break: column of width 1 and height 2 in a 5 x 2.5 box (the layout of
// the classic collapsing-column experiments).
// `obstacle` adds a round post, `parity` is a coarse version of that.
Sim make_scene(const SceneOptions& opt);

// Scripted disturbance applied before the step with the given index; only
// the parity scene uses one, so the port's stir code is compared too.
void scene_pre_step(const std::string& name, Sim& sim, int step_index);

}  // namespace millrace
