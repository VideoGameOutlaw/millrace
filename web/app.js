// Page logic: runs the solver port, draws particles on a 2D canvas and maps
// pointer drags to the stir force.
import { makeScene } from './scenes.js';

const canvas = document.getElementById('tank');
const ctx = canvas.getContext('2d');
const el = (id) => document.getElementById(id);

const WORLD_W = 5.0;
const WORLD_H = 2.5;
const FRAME_DT = 1 / 60;
const state = {
  sim: null,
  scene: 'dam',
  paused: false,
  frames: 0,
  stepMs: 0,
  pointer: null, // { x, y, vx, vy } in world units while dragging
};

// 32 colours from deep blue to near white, indexed by speed.
const palette = [];
for (let k = 0; k < 32; k++) {
  const t = k / 31;
  const r = Math.round(40 + 205 * t);
  const g = Math.round(120 + 125 * t);
  const b = Math.round(225 + 30 * t);
  palette.push(`rgb(${r},${g},${b})`);
}

function currentMethod() {
  return Number(document.querySelector('input[name="method"]:checked').value);
}

function reset() {
  state.scene = el('scene').value;
  state.sim = makeScene({
    name: state.scene,
    nx: Number(el('grid').value),
    method: currentMethod(),
    flipBlend: Number(el('blend').value),
    seed: 1,
  });
  state.frames = 0;
  draw();
  showStats();
}

function resizeCanvas() {
  const ratio = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(200, Math.round(canvas.clientWidth * ratio));
  const h = Math.round(w / 2);
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
}

function draw() {
  const sim = state.sim;
  const w = canvas.width;
  const h = canvas.height;
  const scale = w / WORLD_W;
  ctx.fillStyle = '#070a11';
  ctx.fillRect(0, 0, w, h);
  if (state.scene === 'obstacle') {
    ctx.fillStyle = '#5c5448';
    ctx.beginPath();
    ctx.arc(2.6 * scale, h, 0.45 * scale, Math.PI, 2 * Math.PI);
    ctx.fill();
  }
  const size = Math.max(1.5, sim.dx * scale * 0.62);
  const half = size / 2;
  // Bucket by colour so the fill style changes 32 times, not once a particle.
  const buckets = palette.map(() => []);
  for (let p = 0; p < sim.count; p++) {
    const speed = Math.sqrt(sim.vx[p] * sim.vx[p] + sim.vy[p] * sim.vy[p]);
    const shade = speed * 6;
    buckets[shade < 31 ? Math.floor(shade) : 31].push(p); // NaN lands in 31
  }
  for (let k = 0; k < 32; k++) {
    ctx.fillStyle = palette[k];
    for (const p of buckets[k]) {
      ctx.fillRect(sim.px[p] * scale - half, h - sim.py[p] * scale - half, size, size);
    }
  }
  if (state.pointer) {
    ctx.strokeStyle = 'rgba(255,255,255,0.5)';
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.arc(state.pointer.x * scale, h - state.pointer.y * scale, 0.35 * scale, 0, 2 * Math.PI);
    ctx.stroke();
  }
}

function showStats() {
  const sim = state.sim;
  el('s-particles').textContent = String(sim.count);
  el('s-time').textContent = `${sim.time.toFixed(2)} s`;
  el('s-ms').textContent = `${state.stepMs.toFixed(1)} ms`;
  el('s-pcg').textContent = String(sim.stats.pcgIterations);
  el('s-energy').textContent = sim.kineticEnergy().toFixed(3);
  el('s-div').textContent = sim.stats.maxDivergence.toExponential(1);
}

function tick() {
  resizeCanvas();
  if (!state.paused) {
    const sim = state.sim;
    const t0 = performance.now();
    if (state.pointer) {
      const q = state.pointer;
      sim.stir(q.x, q.y, 0.35, q.vx, q.vy, 0.6);
      q.vx *= 0.8;
      q.vy *= 0.8;
    }
    const steps = sim.advance(FRAME_DT, 0.9);
    const ms = (performance.now() - t0) / steps;
    state.stepMs = state.stepMs === 0 ? ms : state.stepMs * 0.9 + ms * 0.1;
    state.frames++;
    if (state.frames % 6 === 0) showStats();
  }
  draw();
  requestAnimationFrame(tick);
}

function toWorld(event) {
  const box = canvas.getBoundingClientRect();
  return {
    x: ((event.clientX - box.left) / box.width) * WORLD_W,
    y: (1 - (event.clientY - box.top) / box.height) * WORLD_H,
  };
}

canvas.addEventListener('pointerdown', (event) => {
  canvas.setPointerCapture(event.pointerId);
  const q = toWorld(event);
  state.pointer = { x: q.x, y: q.y, vx: 0, vy: 0, t: performance.now() };
});
canvas.addEventListener('pointermove', (event) => {
  if (!state.pointer) return;
  const q = toWorld(event);
  const now = performance.now();
  const dt = Math.max(0.004, (now - state.pointer.t) / 1000);
  const clamp = (v) => Math.max(-8, Math.min(8, v));
  state.pointer.vx = clamp((q.x - state.pointer.x) / dt);
  state.pointer.vy = clamp((q.y - state.pointer.y) / dt);
  state.pointer.x = q.x;
  state.pointer.y = q.y;
  state.pointer.t = now;
});
const release = () => { state.pointer = null; };
canvas.addEventListener('pointerup', release);
canvas.addEventListener('pointercancel', release);

function syncBlend() {
  const flip = currentMethod() === 1;
  el('blend').disabled = !flip;
  el('blend-field').classList.toggle('disabled', !flip);
  el('blend-value').textContent = Number(el('blend').value).toFixed(2);
}

for (const radio of document.querySelectorAll('input[name="method"]')) {
  radio.addEventListener('change', () => {
    // Switch in place: the particles keep their positions and velocities.
    state.sim.method = currentMethod();
    syncBlend();
  });
}
el('blend').addEventListener('input', () => {
  state.sim.flipBlend = Number(el('blend').value);
  syncBlend();
});
el('scene').addEventListener('change', reset);
el('grid').addEventListener('change', reset);
el('reset').addEventListener('click', reset);
el('pause').addEventListener('click', () => {
  state.paused = !state.paused;
  el('pause').textContent = state.paused ? 'Resume' : 'Pause';
});

resizeCanvas();
syncBlend();
reset();
// Handle for the page test.
window.millrace = state;
requestAnimationFrame(tick);
