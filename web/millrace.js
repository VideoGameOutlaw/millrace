// JavaScript port of the millrace 2D solver (PIC / FLIP / APIC on a MAC grid).
// It mirrors the C++ sources operation by operation, so both produce the same
// doubles; web/test/parity.mjs checks that against output of the C++ tool.

import { buildSystem, maxDivergence, solvePcg, subtractPressureGradient } from './pressure.js';

export const PIC = 0;
export const FLIP = 1;
export const APIC = 2;
export const CIRCLE_OBSTACLE = 0;
export const CIRCLE_CONTAINER = 1;

const PARTICLE_RADIUS = 0.72125;
const MAX_SUBSTEPS = 10000.0;

export class Rng {
  constructor(seed) {
    this.s = (Math.imul(seed >>> 0, 2654435761) + 0x9e3779b9) >>> 0;
    if (this.s === 0) this.s = 1;
    for (let k = 0; k < 4; k++) this.next();
  }
  next() {
    let s = this.s;
    s = (s ^ (s << 13)) >>> 0;
    s = (s ^ (s >>> 17)) >>> 0;
    s = (s ^ (s << 5)) >>> 0;
    this.s = s;
    return s;
  }
  uniform() {
    return (this.next() >>> 8) / 16777216.0;
  }
}

// locate(): lower index and fraction of a clamped lattice coordinate.
let locI = 0;
let locF = 0;
function locate(g, n) {
  if (!(g > 0.0)) g = 0.0;
  const hi = n - 1;
  if (g > hi) g = hi;
  let i = Math.floor(g);
  if (i > n - 2) i = n - 2;
  locI = i;
  locF = g - i;
}

function bilinear(f, fnx, fny, gx, gy) {
  locate(gx, fnx);
  const i = locI;
  const fx = locF;
  locate(gy, fny);
  const j = locI;
  const fy = locF;
  const k = i + j * fnx;
  const a = f[k] * (1.0 - fx) + f[k + 1] * fx;
  const b = f[k + fnx] * (1.0 - fx) + f[k + fnx + 1] * fx;
  return a * (1.0 - fy) + b * fy;
}

function openFraction(a, b) {
  if (a > 0.0 && b > 0.0) return 1.0;
  if (a > 0.0) return a / (a - b);
  if (b > 0.0) return b / (b - a);
  return 0.0;
}

function extrapolate(f, valid, nx, ny, layers, old) {
  for (let layer = 0; layer < layers; layer++) {
    old.set(valid);
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const k = i + j * nx;
        if (old[k] !== 0) continue;
        let sum = 0.0;
        let count = 0;
        if (i > 0 && old[k - 1] !== 0) { sum += f[k - 1]; count++; }
        if (i + 1 < nx && old[k + 1] !== 0) { sum += f[k + 1]; count++; }
        if (j > 0 && old[k - nx] !== 0) { sum += f[k - nx]; count++; }
        if (j + 1 < ny && old[k + nx] !== 0) { sum += f[k + nx]; count++; }
        if (count > 0) {
          f[k] = sum / count;
          valid[k] = 1;
        }
      }
    }
  }
}

export class Sim {
  // cfg: { nx, ny, dx, method, flipBlend, gx, gy, rho, freeSurface,
  //        tolerance, maxIterations, extrapolationLayers, capacity }
  constructor(cfg) {
    this.nx = cfg.nx;
    this.ny = cfg.ny;
    this.dx = cfg.dx;
    this.method = cfg.method ?? FLIP;
    this.flipBlend = cfg.flipBlend ?? 0.95;
    this.gx = cfg.gx ?? 0.0;
    this.gy = cfg.gy ?? -9.81;
    this.rho = cfg.rho ?? 1.0;
    this.freeSurface = cfg.freeSurface ?? true;
    this.tolerance = cfg.tolerance ?? 1e-8;
    this.maxIterations = cfg.maxIterations ?? 4000;
    this.extrapolationLayers = cfg.extrapolationLayers ?? 4;
    this.time = 0.0;

    const nx = this.nx;
    const ny = this.ny;
    const nu = (nx + 1) * ny;
    const nv = nx * (ny + 1);
    const nc = nx * ny;
    this.u = new Float64Array(nu);
    this.v = new Float64Array(nv);
    this.oldU = new Float64Array(nu);
    this.oldV = new Float64Array(nv);
    this.sumU = new Float64Array(nu);
    this.sumV = new Float64Array(nv);
    this.newU = new Float64Array(nu);
    this.newV = new Float64Array(nv);
    this.validU = new Int32Array(nu);
    this.validV = new Int32Array(nv);
    this.maskU = new Int32Array(nu);
    this.maskV = new Int32Array(nv);
    this.scratchU = new Int32Array(nu);
    this.scratchV = new Int32Array(nv);
    this.weightU = new Float64Array(nu);
    this.weightV = new Float64Array(nv);
    this.solidPhi = new Float64Array((nx + 1) * (ny + 1));
    this.liquidPhi = new Float64Array(nc).fill(1.0);
    this.pressure = new Float64Array(nc);
    this.diag = new Float64Array(nc);
    this.plusI = new Float64Array(nc);
    this.plusJ = new Float64Array(nc);
    this.rhs = new Float64Array(nc);
    this.pre = new Float64Array(nc);
    this.r = new Float64Array(nc);
    this.z = new Float64Array(nc);
    this.q = new Float64Array(nc);
    this.d = new Float64Array(nc);

    this.count = 0;
    this.capacity = 0;
    this.reserve(cfg.capacity ?? 1024);
    this.hasShapes = false;
    this.stats = { pcgIterations: 0, pcgConverged: true, activeCells: 0, maxDivergence: 0.0 };
    this.setSolids([]);
  }

  get width() { return this.nx * this.dx; }
  get height() { return this.ny * this.dx; }

  reserve(capacity) {
    if (capacity <= this.capacity) return;
    const names = ['px', 'py', 'vx', 'vy', 'cxx', 'cxy', 'cyx', 'cyy'];
    for (const name of names) {
      const next = new Float64Array(capacity);
      if (this[name]) next.set(this[name].subarray(0, this.count));
      this[name] = next;
    }
    this.capacity = capacity;
  }

  push(x, y) {
    if (this.count === this.capacity) this.reserve(this.capacity * 2);
    const p = this.count++;
    this.px[p] = x;
    this.py[p] = y;
    this.vx[p] = 0.0;
    this.vy[p] = 0.0;
    this.cxx[p] = 0.0;
    this.cxy[p] = 0.0;
    this.cyx[p] = 0.0;
    this.cyy[p] = 0.0;
  }

  // shapes: [{ kind, cx, cy, r }]
  setSolids(shapes) {
    const nx = this.nx;
    const ny = this.ny;
    const dx = this.dx;
    this.hasShapes = shapes.length > 0;
    const w = nx * dx;
    const h = ny * dx;
    const phi = this.solidPhi;
    for (let j = 0; j <= ny; j++) {
      for (let i = 0; i <= nx; i++) {
        const x = i * dx;
        const y = j * dx;
        let d = x;
        if (w - x < d) d = w - x;
        if (y < d) d = y;
        if (h - y < d) d = h - y;
        for (const s of shapes) {
          const ex = x - s.cx;
          const ey = y - s.cy;
          const dist = Math.sqrt(ex * ex + ey * ey);
          const sd = s.kind === CIRCLE_OBSTACLE ? dist - s.r : s.r - dist;
          if (sd < d) d = sd;
        }
        phi[i + j * (nx + 1)] = d;
      }
    }
    this.weightU.fill(0.0);
    this.weightV.fill(0.0);
    for (let j = 0; j < ny; j++) {
      for (let i = 1; i < nx; i++) {
        this.weightU[i + j * (nx + 1)] =
          openFraction(phi[i + j * (nx + 1)], phi[i + (j + 1) * (nx + 1)]);
      }
    }
    for (let j = 1; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        this.weightV[i + j * nx] =
          openFraction(phi[i + j * (nx + 1)], phi[i + 1 + j * (nx + 1)]);
      }
    }
  }

  sampleSolid(x, y) {
    return bilinear(this.solidPhi, this.nx + 1, this.ny + 1, x / this.dx, y / this.dx);
  }
  sampleU(x, y) {
    return bilinear(this.u, this.nx + 1, this.ny, x / this.dx, y / this.dx - 0.5);
  }
  sampleV(x, y) {
    return bilinear(this.v, this.nx, this.ny + 1, x / this.dx - 0.5, y / this.dx);
  }

  seed(rng, jitter, inside) {
    const dx = this.dx;
    for (let j = 0; j < this.ny; j++) {
      for (let i = 0; i < this.nx; i++) {
        for (let b = 0; b < 2; b++) {
          for (let a = 0; a < 2; a++) {
            const rx = rng.uniform();
            const ry = rng.uniform();
            const ox = (a + 0.5 + jitter * (rx - 0.5)) * 0.5;
            const oy = (b + 0.5 + jitter * (ry - 0.5)) * 0.5;
            const x = (i + ox) * dx;
            const y = (j + oy) * dx;
            if (!inside(x, y)) continue;
            if (!(this.sampleSolid(x, y) > 0.0)) continue;
            this.push(x, y);
          }
        }
      }
    }
  }

  fillRect(x0, y0, x1, y1, rng, jitter = 1.0) {
    this.seed(rng, jitter, (x, y) => x >= x0 && x < x1 && y >= y0 && y < y1);
  }

  fillDisk(cx, cy, r, rng, jitter = 1.0) {
    this.seed(rng, jitter, (x, y) => {
      const ex = x - cx;
      const ey = y - cy;
      return ex * ex + ey * ey < r * r;
    });
  }

  particlesToGrid() {
    const nx = this.nx;
    const ny = this.ny;
    const dx = this.dx;
    const apic = this.method === APIC;
    const u = this.u;
    const v = this.v;
    const sumU = this.sumU;
    const sumV = this.sumV;
    u.fill(0.0);
    v.fill(0.0);
    sumU.fill(0.0);
    sumV.fill(0.0);
    const n = this.count;
    for (let p = 0; p < n; p++) {
      const x = this.px[p];
      const y = this.py[p];
      {
        locate(x / dx, nx + 1);
        const ci = locI;
        const fx = locF;
        locate(y / dx - 0.5, ny);
        const cj = locI;
        const fy = locF;
        for (let b = 0; b < 2; b++) {
          for (let a = 0; a < 2; a++) {
            const w = (a ? fx : 1.0 - fx) * (b ? fy : 1.0 - fy);
            let val = this.vx[p];
            if (apic) {
              const ox = (ci + a) * dx - x;
              const oy = (cj + b + 0.5) * dx - y;
              val += this.cxx[p] * ox + this.cxy[p] * oy;
            }
            const k = ci + a + (cj + b) * (nx + 1);
            u[k] += w * val;
            sumU[k] += w;
          }
        }
      }
      {
        locate(x / dx - 0.5, nx);
        const ci = locI;
        const fx = locF;
        locate(y / dx, ny + 1);
        const cj = locI;
        const fy = locF;
        for (let b = 0; b < 2; b++) {
          for (let a = 0; a < 2; a++) {
            const w = (a ? fx : 1.0 - fx) * (b ? fy : 1.0 - fy);
            let val = this.vy[p];
            if (apic) {
              const ox = (ci + a + 0.5) * dx - x;
              const oy = (cj + b) * dx - y;
              val += this.cyx[p] * ox + this.cyy[p] * oy;
            }
            const k = ci + a + (cj + b) * nx;
            v[k] += w * val;
            sumV[k] += w;
          }
        }
      }
    }
    for (let k = 0; k < u.length; k++) {
      const w = sumU[k];
      this.validU[k] = w > 0.0 ? 1 : 0;
      u[k] = w > 0.0 ? u[k] / w : 0.0;
    }
    for (let k = 0; k < v.length; k++) {
      const w = sumV[k];
      this.validV[k] = w > 0.0 ? 1 : 0;
      v[k] = w > 0.0 ? v[k] / w : 0.0;
    }
  }

  updateLiquidPhi() {
    const nx = this.nx;
    const ny = this.ny;
    const dx = this.dx;
    const phi = this.liquidPhi;
    if (!this.freeSurface) {
      phi.fill(-0.5 * dx);
      return;
    }
    const radius = PARTICLE_RADIUS * dx;
    phi.fill(3.0 * dx);
    const n = this.count;
    for (let p = 0; p < n; p++) {
      const x = this.px[p];
      const y = this.py[p];
      if (!(x >= 0.0 && x <= this.width && y >= 0.0 && y <= this.height)) continue;
      const ci = Math.floor(x / dx);
      const cj = Math.floor(y / dx);
      for (let j = cj - 2; j <= cj + 2; j++) {
        if (j < 0 || j >= ny) continue;
        for (let i = ci - 2; i <= ci + 2; i++) {
          if (i < 0 || i >= nx) continue;
          const ex = (i + 0.5) * dx - x;
          const ey = (j + 0.5) * dx - y;
          const d = Math.sqrt(ex * ex + ey * ey) - radius;
          if (d < phi[i + j * nx]) phi[i + j * nx] = d;
        }
      }
    }
    if (!this.hasShapes) return;
    const sp = this.solidPhi;
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        if (!(phi[i + j * nx] < 0.5 * dx)) continue;
        const k = i + j * (nx + 1);
        const s = 0.25 * (sp[k] + sp[k + 1] + sp[k + nx + 1] + sp[k + nx + 2]);
        if (s < 0.0) phi[i + j * nx] = -0.5 * dx;
      }
    }
  }

  // Closed faces: zero on the box boundary; inside a shape only the part of
  // the velocity that points into the solid is removed (free slip).
  constrainSolidFaces() {
    const nx = this.nx;
    const ny = this.ny;
    const u = this.u;
    const v = this.v;
    for (let j = 0; j < ny; j++) {
      u[j * (nx + 1)] = 0.0;
      u[nx + j * (nx + 1)] = 0.0;
    }
    for (let i = 0; i < nx; i++) {
      v[i] = 0.0;
      v[i + ny * nx] = 0.0;
    }
    if (!this.hasShapes) return;
    const dx = this.dx;
    const h = 0.5 * dx;
    const newU = this.newU;
    const newV = this.newV;
    newU.set(u);
    newV.set(v);
    for (let j = 0; j < ny; j++) {
      for (let i = 1; i < nx; i++) {
        const k = i + j * (nx + 1);
        if (this.weightU[k] > 0.0) continue;
        const x = i * dx;
        const y = (j + 0.5) * dx;
        const gx = this.sampleSolid(x + h, y) - this.sampleSolid(x - h, y);
        const gy = this.sampleSolid(x, y + h) - this.sampleSolid(x, y - h);
        const len2 = gx * gx + gy * gy;
        if (!(len2 > 0.0)) {
          newU[k] = 0.0;
          continue;
        }
        const uu = u[k];
        const vv = this.sampleV(x, y);
        const into = uu * gx + vv * gy;
        if (into < 0.0) newU[k] = uu - into * gx / len2;
      }
    }
    for (let j = 1; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const k = i + j * nx;
        if (this.weightV[k] > 0.0) continue;
        const x = (i + 0.5) * dx;
        const y = j * dx;
        const gx = this.sampleSolid(x + h, y) - this.sampleSolid(x - h, y);
        const gy = this.sampleSolid(x, y + h) - this.sampleSolid(x, y - h);
        const len2 = gx * gx + gy * gy;
        if (!(len2 > 0.0)) {
          newV[k] = 0.0;
          continue;
        }
        const uu = this.sampleU(x, y);
        const vv = v[k];
        const into = uu * gx + vv * gy;
        if (into < 0.0) newV[k] = vv - into * gy / len2;
      }
    }
    u.set(newU);
    v.set(newV);
  }

  project(dt) {
    const scale = dt / (this.rho * this.dx * this.dx);
    this.stats.activeCells = buildSystem(this, scale);
    this.stats.pcgIterations = solvePcg(this);
    subtractPressureGradient(this, dt / this.rho);
    this.stats.maxDivergence = maxDivergence(this);
    extrapolate(this.u, this.validU, this.nx + 1, this.ny, this.extrapolationLayers, this.scratchU);
    extrapolate(this.v, this.validV, this.nx, this.ny + 1, this.extrapolationLayers, this.scratchV);
    this.constrainSolidFaces();
  }

  gridToParticles() {
    const nx = this.nx;
    const ny = this.ny;
    const dx = this.dx;
    const flip = this.method === FLIP;
    const apic = this.method === APIC;
    const blend = this.flipBlend;
    const n = this.count;
    for (let p = 0; p < n; p++) {
      const x = this.px[p];
      const y = this.py[p];
      {
        locate(x / dx, nx + 1);
        const ci = locI;
        const fx = locF;
        locate(y / dx - 0.5, ny);
        const cj = locI;
        const fy = locF;
        const k = ci + cj * (nx + 1);
        const f00 = this.u[k];
        const f10 = this.u[k + 1];
        const f01 = this.u[k + nx + 1];
        const f11 = this.u[k + nx + 2];
        const lo = f00 * (1.0 - fx) + f10 * fx;
        const hi = f01 * (1.0 - fx) + f11 * fx;
        const pic = lo * (1.0 - fy) + hi * fy;
        if (flip) {
          const olo = this.oldU[k] * (1.0 - fx) + this.oldU[k + 1] * fx;
          const ohi = this.oldU[k + nx + 1] * (1.0 - fx) + this.oldU[k + nx + 2] * fx;
          const old = olo * (1.0 - fy) + ohi * fy;
          this.vx[p] = blend * (this.vx[p] + (pic - old)) + (1.0 - blend) * pic;
        } else {
          this.vx[p] = pic;
        }
        if (apic) {
          this.cxx[p] = ((f10 - f00) * (1.0 - fy) + (f11 - f01) * fy) / dx;
          this.cxy[p] = ((f01 - f00) * (1.0 - fx) + (f11 - f10) * fx) / dx;
        }
      }
      {
        locate(x / dx - 0.5, nx);
        const ci = locI;
        const fx = locF;
        locate(y / dx, ny + 1);
        const cj = locI;
        const fy = locF;
        const k = ci + cj * nx;
        const f00 = this.v[k];
        const f10 = this.v[k + 1];
        const f01 = this.v[k + nx];
        const f11 = this.v[k + nx + 1];
        const lo = f00 * (1.0 - fx) + f10 * fx;
        const hi = f01 * (1.0 - fx) + f11 * fx;
        const pic = lo * (1.0 - fy) + hi * fy;
        if (flip) {
          const olo = this.oldV[k] * (1.0 - fx) + this.oldV[k + 1] * fx;
          const ohi = this.oldV[k + nx] * (1.0 - fx) + this.oldV[k + nx + 1] * fx;
          const old = olo * (1.0 - fy) + ohi * fy;
          this.vy[p] = blend * (this.vy[p] + (pic - old)) + (1.0 - blend) * pic;
        } else {
          this.vy[p] = pic;
        }
        if (apic) {
          this.cyx[p] = ((f10 - f00) * (1.0 - fy) + (f11 - f01) * fy) / dx;
          this.cyy[p] = ((f01 - f00) * (1.0 - fx) + (f11 - f10) * fx) / dx;
        }
      }
    }
  }

  advectParticles(dt) {
    const dx = this.dx;
    const lo = 0.01 * dx;
    const xmax = this.width - lo;
    const ymax = this.height - lo;
    const n = this.count;
    for (let p = 0; p < n; p++) {
      let x = this.px[p];
      let y = this.py[p];
      const u1 = this.sampleU(x, y);
      const v1 = this.sampleV(x, y);
      const mx = x + 0.5 * dt * u1;
      const my = y + 0.5 * dt * v1;
      const u2 = this.sampleU(mx, my);
      const v2 = this.sampleV(mx, my);
      x += dt * u2;
      y += dt * v2;
      if (this.hasShapes) {
        const phi = this.sampleSolid(x, y);
        if (phi < 0.0) {
          const h = 0.5 * dx;
          const gx = this.sampleSolid(x + h, y) - this.sampleSolid(x - h, y);
          const gy = this.sampleSolid(x, y + h) - this.sampleSolid(x, y - h);
          const len = Math.sqrt(gx * gx + gy * gy);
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
      this.px[p] = x;
      this.py[p] = y;
    }
  }

  step(dt) {
    this.particlesToGrid();
    this.maskU.set(this.validU);
    this.maskV.set(this.validV);
    extrapolate(this.u, this.validU, this.nx + 1, this.ny, 2, this.scratchU);
    extrapolate(this.v, this.validV, this.nx, this.ny + 1, 2, this.scratchV);
    this.validU.set(this.maskU);
    this.validV.set(this.maskV);
    this.constrainSolidFaces();
    if (this.method === FLIP) {
      this.oldU.set(this.u);
      this.oldV.set(this.v);
    }
    for (let k = 0; k < this.u.length; k++) this.u[k] += dt * this.gx;
    for (let k = 0; k < this.v.length; k++) this.v[k] += dt * this.gy;
    this.updateLiquidPhi();
    this.project(dt);
    this.gridToParticles();
    this.advectParticles(dt);
    this.time += dt;
  }

  advance(duration, cfl = 0.9) {
    const g = Math.sqrt(this.gx * this.gx + this.gy * this.gy);
    const minDt = duration / MAX_SUBSTEPS;
    let remaining = duration;
    let steps = 0;
    while (remaining > 1e-12 * duration) {
      const speed = this.maxSpeed() + Math.sqrt(g * this.dx);
      let dt = remaining;
      if (speed > 0.0) {
        const limit = cfl * this.dx / speed;
        if (limit < dt) dt = limit;
      }
      if (!(dt >= minDt)) dt = minDt < remaining ? minDt : remaining;
      this.step(dt);
      remaining -= dt;
      steps++;
    }
    return steps;
  }

  stir(x, y, radius, vx, vy, strength) {
    const r2 = radius * radius;
    const n = this.count;
    for (let p = 0; p < n; p++) {
      const ex = this.px[p] - x;
      const ey = this.py[p] - y;
      const d2 = ex * ex + ey * ey;
      if (!(d2 < r2)) continue;
      const w = strength * (1.0 - d2 / r2);
      this.vx[p] += w * (vx - this.vx[p]);
      this.vy[p] += w * (vy - this.vy[p]);
    }
  }

  maxSpeed() {
    let m = 0.0;
    for (let p = 0; p < this.count; p++) {
      const a = this.vx[p] < 0.0 ? -this.vx[p] : this.vx[p];
      const b = this.vy[p] < 0.0 ? -this.vy[p] : this.vy[p];
      if (a > m) m = a;
      if (b > m) m = b;
    }
    return m;
  }

  kineticEnergy() {
    let s = 0.0;
    for (let p = 0; p < this.count; p++) s += this.vx[p] * this.vx[p] + this.vy[p] * this.vy[p];
    return 0.5 * (this.rho * this.dx * this.dx / 4.0) * s;
  }
}
