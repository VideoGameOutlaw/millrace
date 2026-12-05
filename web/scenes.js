// Scene set-ups for the page and the parity test; the first three mirror
// src/scenes.cpp.
import { CIRCLE_OBSTACLE, FLIP, Rng, Sim } from './millrace.js';

// The dam-break family of scenes of the C++ tool, plus two page-only ones.
export function makeScene({ name = 'dam', nx = 100, method = FLIP, flipBlend = 0.95, seed = 1 }) {
  const rng = new Rng(seed);
  const dx = 5.0 / nx;
  const ny = Math.floor(2.5 / dx + 0.5);
  const sim = new Sim({ nx, ny, dx, method, flipBlend });
  if (name === 'obstacle' || name === 'parity') {
    sim.setSolids([{ kind: CIRCLE_OBSTACLE, cx: 2.6, cy: 0.0, r: 0.45 }]);
  }
  if (name === 'double') {
    sim.fillRect(0.0, 0.0, 0.9, 1.9, rng);
    sim.fillRect(4.1, 0.0, 5.0, 1.9, rng);
  } else if (name === 'drop') {
    sim.fillRect(0.0, 0.0, 5.0, 0.5, rng);
    sim.fillDisk(2.5, 1.7, 0.45, rng);
  } else {
    sim.fillRect(0.0, 0.0, 1.0, 2.0, rng);
  }
  return sim;
}

export function scenePreStep(name, sim, stepIndex) {
  if (name !== 'parity') return;
  if (stepIndex < 20 || stepIndex >= 40) return;
  const x = 0.5 + 0.05 * (stepIndex - 20);
  sim.stir(x, 0.6, 0.5, 3.0, 2.0, 0.5);
}
