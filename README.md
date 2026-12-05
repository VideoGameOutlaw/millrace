# millrace

millrace is a 2D incompressible liquid simulator in dependency-free C++20 that implements the PIC, FLIP and APIC particle-grid methods on a staggered (MAC) grid and checks them against known answers.

**[Open the live demo](https://videogameoutlaw.github.io/millrace/)**

![Dam break running over a round post, APIC, 160 x 80 grid](docs/dam-break.png)

> Built by Claude Fable 5.2, published as an experiment.

The picture is frame 38 written by the command-line tool (`--scene obstacle --method apic --nx 160 --scale 4`), recompressed afterwards because the built-in PNG writer does not compress.

## Features

- MAC grid with particle-to-grid and grid-to-particle transfers for PIC, FLIP (with an adjustable PIC/FLIP blend) and APIC (one affine matrix per particle).
- Pressure projection with a conjugate gradient solver preconditioned by MIC(0), working on stencil arrays instead of an assembled sparse matrix. Plain CG and Jacobi are available for comparison.
- Free surface from a particle level set with a ghost-fluid pressure boundary; solid walls and round obstacles through face-fraction (variational, cut-cell) weights.
- A grid-only solver with semi-Lagrangian advection and explicit viscosity, used as the reference for the Taylor-Green tests.
- Headless command-line tool: PNG or PPM frames from its own encoder, CSV metrics, full-precision state dumps, deterministic for a given seed.
- Canvas 2D web page with a dam break, method switch and drag-to-stir. It runs a JavaScript port of the solver that matches the C++ output bit for bit on the test scenarios.
- No GPU code anywhere, no third-party libraries.

## How it works

Each step moves momentum from particles to the grid, makes the grid velocity divergence-free, and moves the result back.

1. **Particles to grid.** Every particle spreads its velocity to the four nearest `u` faces and the four nearest `v` faces with bilinear weights; a face value is the weighted mean. APIC adds `C (x_face - x_particle)` to each contribution, where `C` holds the gradients of `u` and `v` stored on the particle.
2. **Forces.** Gravity is added on the grid.
3. **Level set.** The liquid is the union of discs around the particles; its signed distance is sampled at cell centres.
4. **Projection.** For every liquid cell the solver builds one row of a symmetric 5-point system. Each face term is scaled by the open fraction of that face, which is what makes solid walls that cut through cells behave (Batty, Bertails and Bridson, 2007). A face between liquid and air uses the ghost-fluid method: pressure is zero on the interface, a fraction `theta` of a cell away, so the term is divided by `theta` (Gibou et al., 2002). The system is solved with conjugate gradients and the modified incomplete Cholesky preconditioner MIC(0) from Bridson's book, with `tau = 0.97`. The pressure gradient is then subtracted from the face velocities.
5. **Extrapolation.** Velocities are copied outward a few cells so particles near the surface read sensible values.
6. **Grid to particles.** PIC takes the interpolated grid velocity. FLIP adds the interpolated *change* of the grid velocity to the particle's own velocity, optionally blended with PIC. APIC takes the interpolated velocity and the gradient of the interpolant as the new `C`.
7. **Advection.** Particles move through the grid velocity field with the midpoint rule and are pushed out of solids.

Faces that lie completely inside a solid are not part of the pressure system, but particles next to a wall interpolate from them. On the box boundary those faces are zero. Inside a round shape they take the extrapolated velocity with only its into-the-wall part removed, so the wall is free-slip and the liquid can leave it.

`advance()` picks each sub-step from the CFL number (largest particle speed plus the speed gravity adds in one cell) and never takes more than 10000 sub-steps per call. `step()` takes any step size; steps far above the CFL limit are inaccurate but stay finite (tested at CFL numbers up to about 9).

All arithmetic in the solver is `+ - * /` and `sqrt`, and the build disables fused multiply-add, so results do not depend on the math library.

## Verification

`ctest` runs 34 tests in 9 groups. These are the measured values from the test output; the test thresholds are looser than the numbers shown.

| Check | Result |
|---|---|
| Divergence after projection (48 x 48, random field, round post, free surface) | 84.8 1/s before, 4.1e-11 after |
| PCG against dense Gaussian elimination (12 x 12 with a post, all three preconditioners) | agree to 1e-10 relative; the assembled operator is exactly symmetric |
| Hydrostatic tank, flat analytic surface, box and round tank | max velocity 5.5e-15 and 1.5e-15 m/s; pressure matches `rho g depth` to 3e-11 Pa |
| Hydrostatic tank through the full particle pipeline, 2 s | spurious speed up to 2.6% (PIC), 5.0% (FLIP), 4.1% (APIC) of `sqrt(g h)`; test bound 8% |
| Rigid rotation, 50 scatter/gather round trips | APIC keeps 1.000000000000000 of the angular momentum, PIC keeps 0.929 |
| Liquid spinning in a round drum, full solver, about one turn, 64 x 64 | angular momentum kept: APIC 0.910, FLIP 0.916, PIC 0.794 (exact answer: 1) |
| Same drum, APIC, loss per turn at 24, 48, 96 cells | 0.199, 0.112, 0.063: first order in the cell size |
| Taylor-Green vortex with viscosity 0.1 at t = 1, grid solver | L2 error 2.8e-2, 1.5e-2, 7.5e-3 at 16, 32, 64 cells: order 0.93 and 0.97 |
| Inviscid Taylor-Green, energy kept at t = 1 on 32 x 32 | semi-Lagrangian 0.923, PIC 0.861, FLIP 0.977, APIC 0.975 |
| Dam break, fastest front speed against Ritter's `2 sqrt(g h0)` = 8.86 m/s, 100 x 50 | 0.70 (PIC), 0.72 (FLIP), 0.70 (APIC) of it; must stay below 1 |
| Dam break, front position at t = 0.5 s on 40, 80, 160 cells | PIC 2.732, 2.869, 2.914; FLIP 2.893, 2.951, 2.952; APIC 2.934, 2.941, 2.953 |
| MIC(0) with `tau = 1` on a system whose solution is constant | 1 iteration, error 5.7e-15 (the factorisation keeps row sums) |
| Fixed steps at CFL numbers up to 8.8, dam break, 30 steps | all particles finite and inside; kinetic energy below `m g h0` |
| Dam break over the round post, 1.5 s | deepest particle 0.022 cells inside the post, none lost |
| PNG writer | chunk CRCs, Adler-32 and stored-block limits checked in the tests; frames also decode with Python's `zlib` (`scripts/check-png.py`) |
| JavaScript port against the C++ tool, four scenarios | largest difference in any particle coordinate or velocity: 0 |

Notes on the weaker rows:

- **Dam break.** There is no comparison with experiment. An earlier version compared the front with a table of Martin and Moyce (1952) data points that could not be checked against the paper, so it was removed. What is left is exact or self-referential: Ritter's shallow-water front speed `2 sqrt(g h0)` is an upper bound for a finite column (the tests check it at every frame), and the front position settles under grid refinement (the last doubling moves it by 2.4% of the distance travelled for PIC, 0.1% for FLIP, 0.6% for APIC). The lower limit in the test, 0.6 of Ritter's speed, is only a regression band around the measured 0.70 to 0.72. Neither check proves the front speed is right.
- **Convergence order.** The grid solver is first order, and that is what the scheme should give: semi-Lagrangian advection with bilinear interpolation loses `O(dx^2)` per step and takes `O(1/dx)` steps, and the advection, viscosity and projection are split to first order in time. Its energy decays about 4% faster than the analytic rate at 64 cells. Nothing in the code is expected to be second order; the PIC, FLIP and APIC transfers use the same bilinear weights.
- **Drum.** A free-slip wall exerts no torque, so the exact answer is 1 and no method reaches it. The loss halves when the cell size halves (0.199, 0.112, 0.063 per turn for APIC), so it is a first-order error of the wall treatment: the velocity in closed faces is a constant extrapolation, and the cut-cell flux uses the face-centre velocity. The transfers themselves keep the angular momentum of a rigid rotation to 15 digits with APIC (the row above). An earlier version zeroed the closed faces, which acted like a no-slip wall and cost APIC 16% per turn at 64 cells; that was a bug and is fixed.

## Benchmarks

Single thread, Release build, on one desktop machine. Use them as relative numbers.

| grid | particles | method | ms / step | particle-steps / s | mean PCG iterations |
|---|---|---|---|---|---|
| 100 x 50 | 3200 | PIC | 2.43 | 1.32e6 | 26.9 |
| 100 x 50 | 3200 | FLIP | 2.47 | 1.29e6 | 26.9 |
| 100 x 50 | 3200 | APIC | 2.45 | 1.30e6 | 26.8 |
| 200 x 100 | 12800 | PIC | 12.22 | 1.05e6 | 41.6 |
| 200 x 100 | 12800 | FLIP | 12.28 | 1.04e6 | 41.6 |
| 200 x 100 | 12800 | APIC | 12.56 | 1.02e6 | 42.0 |
| 400 x 200 | 51200 | PIC | 75.85 | 6.75e5 | 72.1 |
| 400 x 200 | 51200 | FLIP | 76.19 | 6.72e5 | 72.3 |
| 400 x 200 | 51200 | APIC | 78.19 | 6.55e5 | 72.4 |

The dam break fills only a fifth of the domain at the start, so most of each step is the pressure solve over the whole grid, not particle work.

PCG iterations to a relative residual of 1e-8 on an `n x n` tank with a free surface and a random right-hand side:

| grid | CG | Jacobi | MIC(0), tau 0.97 | time | MIC(0), tau 0.999 |
|---|---|---|---|---|---|
| 32 x 32 | 159 | 143 | 28 | 0.47 ms | 30 |
| 64 x 64 | 283 | 279 | 43 | 2.8 ms | 40 |
| 128 x 128 | 572 | 544 | 74 | 22 ms | 55 |
| 256 x 256 | 1512 | 1065 | 139 | 168 ms | 78 |
| 512 x 512 | 1978 | 1983 | 256 | 1695 ms | 128 |

MIC(0) needs 5 to 11 times fewer iterations than CG. With the default `tau = 0.97` its count grows like `n^0.80` over this range, not like `n^0.5`. That is a property of a fixed `tau`, not a defect of the implementation: the factorisation follows Bridson's formulation (same pivot formula, `sigma = 0.25` safety, lexicographic order, ghost-fluid terms on the diagonal), and with `tau = 1` it reproduces constant vectors exactly, which a test checks. The `n^0.5` bound of the modified factorisation needs `tau` to approach 1 as the grid is refined; a fixed 0.97 keeps up to about 64 cells and drifts towards plain incomplete Cholesky (`tau = 0`: 617 iterations at 512 x 512, about `n^1`) beyond that. With `tau = 0.999` the measured growth is `n^0.52`. The default stays at the textbook 0.97, which is about as good at the grid sizes the demo uses (28 against 30 iterations at 32 cells, 43 against 40 at 64); `PcgOptions::mic_tau` changes it.

## Build, test, run

Needs CMake 3.16 or newer and a C++20 compiler (GCC or Clang).

```sh
cmake -S . -B out -DCMAKE_BUILD_TYPE=Release
cmake --build out -j 4
ctest --test-dir out --output-on-failure
./out/millrace_bench
```

Run a scene and write frames and metrics:

```sh
mkdir frames
./out/millrace --scene dam --method apic --nx 128 --frames 120 --out frames --csv frames/metrics.csv
```

Scenes: `dam`, `obstacle`, `tank`, `disk` (the spinning drum), `taylor`, `parity`. Other options: `--blend`, `--seed`, `--frame-dt`, `--fixed-dt`, `--cfl`, `--format png|ppm`, `--scale`, `--every`, `--state`. Run `./out/millrace --help` for the list. The CSV has one row per frame with time, sub-steps, particle count, kinetic energy, maximum speed, front position, angular momentum, PCG iterations, active cells and the divergence left after projection.

As a library, the pieces are in `include/millrace/`:

```cpp
#include "millrace/sim.hpp"

millrace::SimConfig cfg;
cfg.nx = 96; cfg.ny = 48; cfg.dx = 5.0 / 96;
cfg.method = millrace::Method::APIC;
millrace::Sim sim(cfg);
millrace::Rng rng(1);
sim.fill_rect(0.0, 0.0, 1.0, 2.0, rng);
sim.advance(1.0 / 60.0);   // CFL-limited sub-steps
```

### Web page

Emscripten was not available, so the page does not run the C++ code. `web/millrace.js` and `web/pressure.js` are a line-for-line port of the particle solver, and the port is tested against the C++ tool:

```sh
sh scripts/parity.sh                # against the committed C++ states
sh scripts/parity.sh out/millrace   # against a fresh build
sh scripts/parity.sh out/millrace --check   # the build must also reproduce the committed states byte for byte
```

Serve the `web` folder with any static file server to use the page locally. `web/test/page.mjs` is a Playwright script that checks the page at 375 px and 1280 px (layout, every scene draws, method switch, drag-to-stir, pause); it needs Playwright installed where it is run and is not part of CI.

## Limitations

- 2D only. A 3D solver was in scope if time allowed and was not built.
- The continuous integration workflows have not run yet. The code was built and tested only with Apple Clang on macOS, including an ASan/UBSan run; GCC and Linux are untested. The sources were read for the usual GCC-only problems (missing headers, argument evaluation order, optimiser-derived warnings), and the build does not turn GCC's `array-bounds`, `stringop-overflow`, `maybe-uninitialized` and `restrict` warnings into errors because they could not be tried here.
- No WebAssembly build; the page uses the JavaScript port. The grid-only solver and the Taylor-Green scene are not ported.
- Solid shapes are limited to the box, round obstacles and a round container. Curved walls are first-order accurate: liquid spinning in a round drum loses 9% of its angular momentum per turn at 64 cells. The pressure solve enforces zero flow through a wall in both directions (no inequality constraint), so liquid may cling to a wall it should separate from.
- Particles are never reseeded and there is no volume correction, so long runs slowly lose or bunch liquid. FLIP is noisy by nature; the blend only hides that.
- No surface tension and no viscosity in the particle solver. A free blob under tension (for example a spinning disc with no container) sheds particles.
- The ghost-fluid fraction is clamped at 0.01, and the particle level set is bumpy, which is where the spurious hydrostatic currents come from.
- The grid solver is first order and its viscosity is explicit and sub-stepped.
- The PNG encoder writes stored (uncompressed) deflate blocks, so frames are large.
- The dam break is not validated against experiment; see the notes under Verification.
- MIC(0) uses a fixed `tau`, so its iteration count grows faster than `n^0.5` on fine grids.
- `advance()` stops refining the time step after 10000 sub-steps per call, and a step with non-finite input gives non-finite output instead of an error.

## License

MIT. See [LICENSE](LICENSE).
