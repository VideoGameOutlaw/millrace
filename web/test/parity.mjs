// Runs the JavaScript port on fixed scenarios and compares every particle
// with a state file written by the C++ tool (`millrace --state`).
// usage: node web/test/parity.mjs [directory with state files]
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { PIC, FLIP, APIC } from '../millrace.js';
import { makeScene, scenePreStep } from '../scenes.js';

const here = dirname(fileURLToPath(import.meta.url));
const dir = process.argv[2] ?? join(here, 'reference');
const TOLERANCE = 1e-9;

// Keep in step with scripts/parity.sh.
const cases = [
  { file: 'parity-pic.txt', name: 'parity', nx: 40, method: PIC, frames: 160, fixedDt: 0.004 },
  { file: 'parity-flip.txt', name: 'parity', nx: 40, method: FLIP, frames: 160, fixedDt: 0.004 },
  { file: 'parity-apic.txt', name: 'parity', nx: 40, method: APIC, frames: 160, fixedDt: 0.004 },
  { file: 'dam-flip-cfl.txt', name: 'dam', nx: 48, method: FLIP, frames: 40, frameDt: 0.01 },
];

let failed = 0;
for (const c of cases) {
  const sim = makeScene({ name: c.name, nx: c.nx, method: c.method, seed: 1 });
  for (let frame = 0; frame < c.frames; frame++) {
    scenePreStep(c.name, sim, frame);
    if (c.fixedDt) sim.step(c.fixedDt);
    else sim.advance(c.frameDt, 0.9);
  }
  const lines = readFileSync(join(dir, c.file), 'utf8').trim().split('\n');
  const count = Number(lines[0]);
  let worst = 0;
  let moved = 0;
  if (count !== sim.count || lines.length !== count + 1) {
    console.log(`FAIL ${c.file}: ${sim.count} particles in JS, ${count} in C++`);
    failed++;
    continue;
  }
  for (let p = 0; p < count; p++) {
    const [x, y, vx, vy] = lines[p + 1].split(' ').map(Number);
    worst = Math.max(worst, Math.abs(x - sim.px[p]), Math.abs(y - sim.py[p]),
      Math.abs(vx - sim.vx[p]), Math.abs(vy - sim.vy[p]));
    moved = Math.max(moved, Math.abs(vx), Math.abs(vy));
  }
  // `moved` guards against comparing two scenes that never started.
  const ok = worst <= TOLERANCE && moved > 0.5;
  console.log(`${ok ? 'ok  ' : 'FAIL'} ${c.file}: ${count} particles, max |difference| ${worst.toExponential(2)}, max speed ${moved.toFixed(3)}`);
  if (!ok) failed++;
}
process.exit(failed === 0 ? 0 : 1);
