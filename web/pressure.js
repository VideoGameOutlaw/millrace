// Pressure projection of the JavaScript port: the 5-point system as stencil
// arrays, MIC(0) preconditioned conjugate gradients and the gradient update.
// Mirrors src/pressure.cpp; every function takes the Sim that owns the arrays.

const MIN_THETA = 0.01;
const MIC_TAU = 0.97;
const MIC_SIGMA = 0.25;

function liquidFraction(a, b) {
  if (a < 0.0 && b < 0.0) return 1.0;
  if (a < 0.0) return a / (a - b);
  if (b < 0.0) return b / (b - a);
  return 0.0;
}

function dot(a, b) {
  let s = 0.0;
  for (let k = 0; k < a.length; k++) s += a[k] * b[k];
  return s;
}

function maxAbs(a) {
  let m = 0.0;
  for (let k = 0; k < a.length; k++) {
    const v = a[k] < 0.0 ? -a[k] : a[k];
    if (v > m) m = v;
  }
  return m;
}

function weightedDivergence(s, i, j) {
  const nx = s.nx;
  const a = s.weightU[i + 1 + j * (nx + 1)] * s.u[i + 1 + j * (nx + 1)];
  const b = s.weightU[i + j * (nx + 1)] * s.u[i + j * (nx + 1)];
  const c = s.weightV[i + (j + 1) * nx] * s.v[i + (j + 1) * nx];
  const d = s.weightV[i + j * nx] * s.v[i + j * nx];
  return (a - b + c - d) / s.dx;
}

export function buildSystem(s, scale) {
  const nx = s.nx;
  const ny = s.ny;
  const phi = s.liquidPhi;
  s.diag.fill(0.0);
  s.plusI.fill(0.0);
  s.plusJ.fill(0.0);
  s.rhs.fill(0.0);
  let active = 0;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const c = i + j * nx;
      const pc = phi[c];
      if (!(pc < 0.0)) continue;
      let d = 0.0;
      for (let k = 0; k < 4; k++) {
        let w;
        let ni = i;
        let nj = j;
        if (k === 0) { w = s.weightU[i + j * (nx + 1)]; ni = i - 1; }
        else if (k === 1) { w = s.weightU[i + 1 + j * (nx + 1)]; ni = i + 1; }
        else if (k === 2) { w = s.weightV[i + j * nx]; nj = j - 1; }
        else { w = s.weightV[i + (j + 1) * nx]; nj = j + 1; }
        if (!(w > 0.0) || ni < 0 || nj < 0 || ni >= nx || nj >= ny) continue;
        const term = w * scale;
        const pn = phi[ni + nj * nx];
        if (pn < 0.0) {
          d += term;
          if (k === 1) s.plusI[c] = -term;
          if (k === 3) s.plusJ[c] = -term;
        } else {
          let theta = pc / (pc - pn);
          if (theta < MIN_THETA) theta = MIN_THETA;
          d += term / theta;
        }
      }
      if (d === 0.0) continue;
      s.diag[c] = d;
      s.rhs[c] = -weightedDivergence(s, i, j);
      active++;
    }
  }
  return active;
}

function buildMic0(s) {
  const nx = s.nx;
  const ny = s.ny;
  const pre = s.pre;
  const plusI = s.plusI;
  const plusJ = s.plusJ;
  pre.fill(0.0);
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const c = i + j * nx;
      const d = s.diag[c];
      if (d === 0.0) continue;
      let e = d;
      if (i > 0) {
        const a = plusI[c - 1] * pre[c - 1];
        const q = pre[c - 1] * pre[c - 1];
        e -= a * a + MIC_TAU * plusI[c - 1] * plusJ[c - 1] * q;
      }
      if (j > 0) {
        const a = plusJ[c - nx] * pre[c - nx];
        const q = pre[c - nx] * pre[c - nx];
        e -= a * a + MIC_TAU * plusJ[c - nx] * plusI[c - nx] * q;
      }
      if (e < MIC_SIGMA * d) e = d;
      pre[c] = 1.0 / Math.sqrt(e);
    }
  }
}

function applyMic0(s) {
  const nx = s.nx;
  const ny = s.ny;
  const { diag, plusI, plusJ, pre, r, q, z } = s;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const c = i + j * nx;
      if (diag[c] === 0.0) {
        q[c] = 0.0;
        continue;
      }
      let t = r[c];
      if (i > 0) t -= plusI[c - 1] * pre[c - 1] * q[c - 1];
      if (j > 0) t -= plusJ[c - nx] * pre[c - nx] * q[c - nx];
      q[c] = t * pre[c];
    }
  }
  for (let j = ny - 1; j >= 0; j--) {
    for (let i = nx - 1; i >= 0; i--) {
      const c = i + j * nx;
      if (diag[c] === 0.0) {
        z[c] = 0.0;
        continue;
      }
      let t = q[c];
      if (i + 1 < nx) t -= plusI[c] * pre[c] * z[c + 1];
      if (j + 1 < ny) t -= plusJ[c] * pre[c] * z[c + nx];
      z[c] = t * pre[c];
    }
  }
}

function applySystem(s, x, y) {
  const nx = s.nx;
  const ny = s.ny;
  const { diag, plusI, plusJ } = s;
  for (let j = 0; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const c = i + j * nx;
      let t = diag[c] * x[c];
      if (i > 0) t += plusI[c - 1] * x[c - 1];
      if (i + 1 < nx) t += plusI[c] * x[c + 1];
      if (j > 0) t += plusJ[c - nx] * x[c - nx];
      if (j + 1 < ny) t += plusJ[c] * x[c + nx];
      y[c] = t;
    }
  }
}

// MIC(0) preconditioned conjugate gradient; returns the iteration count.
export function solvePcg(s) {
  const { pressure: p, r, z, q, d } = s;
  p.fill(0.0);
  r.set(s.rhs);
  const bmax = maxAbs(r);
  s.stats.pcgConverged = true;
  if (bmax === 0.0) return 0;
  if (!(bmax * 0.0 === 0.0)) {
    s.stats.pcgConverged = false;
    return 0;
  }
  z.fill(0.0);
  q.fill(0.0);
  buildMic0(s);
  applyMic0(s);
  d.set(z);
  let sigma = dot(z, r);
  let iterations = 0;
  s.stats.pcgConverged = false;
  for (let it = 1; it <= s.maxIterations; it++) {
    applySystem(s, d, q);
    const dq = dot(d, q);
    if (!(dq > 0.0)) break;
    const alpha = sigma / dq;
    for (let k = 0; k < r.length; k++) {
      p[k] += alpha * d[k];
      r[k] -= alpha * q[k];
    }
    iterations = it;
    if (maxAbs(r) / bmax <= s.tolerance) {
      s.stats.pcgConverged = true;
      break;
    }
    applyMic0(s);
    const sigmaNew = dot(z, r);
    const beta = sigmaNew / sigma;
    for (let k = 0; k < d.length; k++) d[k] = z[k] + beta * d[k];
    sigma = sigmaNew;
  }
  return iterations;
}

export function subtractPressureGradient(s, dtOverRho) {
  const nx = s.nx;
  const ny = s.ny;
  const dx = s.dx;
  const phi = s.liquidPhi;
  const p = s.pressure;
  for (let j = 0; j < ny; j++) {
    for (let i = 1; i < nx; i++) {
      const a = phi[i - 1 + j * nx];
      const b = phi[i + j * nx];
      const k = i + j * (nx + 1);
      if (!(s.weightU[k] > 0.0) || !(a < 0.0 || b < 0.0)) continue;
      let theta = liquidFraction(a, b);
      if (theta < MIN_THETA) theta = MIN_THETA;
      s.u[k] -= dtOverRho * (p[i + j * nx] - p[i - 1 + j * nx]) / (dx * theta);
      s.validU[k] = 1;
    }
  }
  for (let j = 1; j < ny; j++) {
    for (let i = 0; i < nx; i++) {
      const a = phi[i + (j - 1) * nx];
      const b = phi[i + j * nx];
      const k = i + j * nx;
      if (!(s.weightV[k] > 0.0) || !(a < 0.0 || b < 0.0)) continue;
      let theta = liquidFraction(a, b);
      if (theta < MIN_THETA) theta = MIN_THETA;
      s.v[k] -= dtOverRho * (p[i + j * nx] - p[i + (j - 1) * nx]) / (dx * theta);
      s.validV[k] = 1;
    }
  }
}

export function maxDivergence(s) {
  let m = 0.0;
  for (let j = 0; j < s.ny; j++) {
    for (let i = 0; i < s.nx; i++) {
      if (!(s.liquidPhi[i + j * s.nx] < 0.0)) continue;
      let d = weightedDivergence(s, i, j);
      if (d < 0.0) d = -d;
      if (d > m) m = d;
    }
  }
  return m;
}
