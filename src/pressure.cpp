#include "millrace/pressure.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace millrace {

namespace {

const double kMinTheta = 0.01;
const double kMicSigma = 0.25;

double weighted_divergence(const Grid2<double>& wu, const Grid2<double>& wv, const MacGrid& g,
                           int i, int j) {
    const double a = wu(i + 1, j) * g.u(i + 1, j);
    const double b = wu(i, j) * g.u(i, j);
    const double c = wv(i, j + 1) * g.v(i, j + 1);
    const double d = wv(i, j) * g.v(i, j);
    return (a - b + c - d) / g.dx;
}

double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) s += a[k] * b[k];
    return s;
}

double max_abs(const std::vector<double>& a) {
    double m = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) {
        const double v = a[k] < 0.0 ? -a[k] : a[k];
        if (v > m) m = v;
    }
    return m;
}

// Modified incomplete Cholesky, level 0: one reciprocal pivot per cell.
void build_mic0(const PressureSystem& s, double tau, Grid2<double>& pre) {
    const int nx = s.diag.nx();
    const int ny = s.diag.ny();
    pre.assign(nx, ny, 0.0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double d = s.diag(i, j);
            if (d == 0.0) continue;
            double e = d;
            if (i > 0) {
                const double a = s.plus_i(i - 1, j) * pre(i - 1, j);
                const double q = pre(i - 1, j) * pre(i - 1, j);
                e -= a * a + tau * s.plus_i(i - 1, j) * s.plus_j(i - 1, j) * q;
            }
            if (j > 0) {
                const double a = s.plus_j(i, j - 1) * pre(i, j - 1);
                const double q = pre(i, j - 1) * pre(i, j - 1);
                e -= a * a + tau * s.plus_j(i, j - 1) * s.plus_i(i, j - 1) * q;
            }
            if (e < kMicSigma * d) e = d;
            pre(i, j) = 1.0 / std::sqrt(e);
        }
    }
}

// z = (L L^T)^-1 r with L = strict lower part of A scaled by the pivots.
void apply_mic0(const PressureSystem& s, const Grid2<double>& pre, const Grid2<double>& r,
                Grid2<double>& q, Grid2<double>& z) {
    const int nx = s.diag.nx();
    const int ny = s.diag.ny();
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (s.diag(i, j) == 0.0) {
                q(i, j) = 0.0;
                continue;
            }
            double t = r(i, j);
            if (i > 0) t -= s.plus_i(i - 1, j) * pre(i - 1, j) * q(i - 1, j);
            if (j > 0) t -= s.plus_j(i, j - 1) * pre(i, j - 1) * q(i, j - 1);
            q(i, j) = t * pre(i, j);
        }
    }
    for (int j = ny - 1; j >= 0; --j) {
        for (int i = nx - 1; i >= 0; --i) {
            if (s.diag(i, j) == 0.0) {
                z(i, j) = 0.0;
                continue;
            }
            double t = q(i, j);
            if (i + 1 < nx) t -= s.plus_i(i, j) * pre(i, j) * z(i + 1, j);
            if (j + 1 < ny) t -= s.plus_j(i, j) * pre(i, j) * z(i, j + 1);
            z(i, j) = t * pre(i, j);
        }
    }
}

}  // namespace

double liquid_fraction(double a, double b) {
    if (a < 0.0 && b < 0.0) return 1.0;
    if (a < 0.0) return a / (a - b);
    if (b < 0.0) return b / (b - a);
    return 0.0;
}

void build_pressure_system(const Grid2<double>& phi, const Grid2<double>& wu,
                           const Grid2<double>& wv, const MacGrid& vel, double scale,
                           PressureSystem& s) {
    const int nx = phi.nx();
    const int ny = phi.ny();
    s.diag.assign(nx, ny, 0.0);
    s.plus_i.assign(nx, ny, 0.0);
    s.plus_j.assign(nx, ny, 0.0);
    s.rhs.assign(nx, ny, 0.0);
    s.active = 0;
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double pc = phi(i, j);
            if (!(pc < 0.0)) continue;
            double d = 0.0;
            // Each face: its weight and the cell on the other side.
            const double w[4] = {wu(i, j), wu(i + 1, j), wv(i, j), wv(i, j + 1)};
            const int ni[4] = {i - 1, i + 1, i, i};
            const int nj[4] = {j, j, j - 1, j + 1};
            for (int k = 0; k < 4; ++k) {
                if (!(w[k] > 0.0) || !phi.inside(ni[k], nj[k])) continue;
                const double term = w[k] * scale;
                const double pn = phi(ni[k], nj[k]);
                if (pn < 0.0) {
                    d += term;
                    if (k == 1) s.plus_i(i, j) = -term;
                    if (k == 3) s.plus_j(i, j) = -term;
                } else {
                    // Ghost fluid: p = 0 on the interface, a fraction theta
                    // of dx away from this cell centre.
                    double theta = pc / (pc - pn);
                    if (theta < kMinTheta) theta = kMinTheta;
                    d += term / theta;
                }
            }
            if (d == 0.0) continue;
            s.diag(i, j) = d;
            s.rhs(i, j) = -weighted_divergence(wu, wv, vel, i, j);
            ++s.active;
        }
    }
}

void apply_system(const PressureSystem& s, const Grid2<double>& x, Grid2<double>& y) {
    const int nx = s.diag.nx();
    const int ny = s.diag.ny();
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            double t = s.diag(i, j) * x(i, j);
            if (i > 0) t += s.plus_i(i - 1, j) * x(i - 1, j);
            if (i + 1 < nx) t += s.plus_i(i, j) * x(i + 1, j);
            if (j > 0) t += s.plus_j(i, j - 1) * x(i, j - 1);
            if (j + 1 < ny) t += s.plus_j(i, j) * x(i, j + 1);
            y(i, j) = t;
        }
    }
}

SolveStats solve_pcg(const PressureSystem& s, Grid2<double>& p, const PcgOptions& opt) {
    const int nx = s.diag.nx();
    const int ny = s.diag.ny();
    SolveStats stats;
    p.assign(nx, ny, 0.0);
    Grid2<double> r = s.rhs;
    const double bmax = max_abs(r.data());
    if (bmax == 0.0) return stats;
    if (!(bmax * 0.0 == 0.0)) {
        // Infinite or NaN right-hand side: nothing to solve.
        stats.converged = false;
        return stats;
    }

    Grid2<double> pre;
    Grid2<double> z(nx, ny, 0.0);
    Grid2<double> q(nx, ny, 0.0);
    Grid2<double> d(nx, ny, 0.0);
    if (opt.precond == Precond::MIC0) build_mic0(s, opt.mic_tau, pre);

    const auto precondition = [&]() {
        if (opt.precond == Precond::MIC0) {
            apply_mic0(s, pre, r, q, z);
        } else if (opt.precond == Precond::Jacobi) {
            for (std::size_t k = 0; k < r.data().size(); ++k) {
                const double dg = s.diag.data()[k];
                z.data()[k] = dg == 0.0 ? 0.0 : r.data()[k] / dg;
            }
        } else {
            z = r;
        }
    };

    precondition();
    d = z;
    double sigma = dot(z.data(), r.data());
    stats.converged = false;
    for (int it = 1; it <= opt.max_iterations; ++it) {
        apply_system(s, d, q);
        const double dq = dot(d.data(), q.data());
        if (!(dq > 0.0)) break;  // also stops on NaN
        const double alpha = sigma / dq;
        for (std::size_t k = 0; k < r.data().size(); ++k) {
            p.data()[k] += alpha * d.data()[k];
            r.data()[k] -= alpha * q.data()[k];
        }
        stats.iterations = it;
        stats.relative_residual = max_abs(r.data()) / bmax;
        if (stats.relative_residual <= opt.tolerance) {
            stats.converged = true;
            break;
        }
        precondition();
        const double sigma_new = dot(z.data(), r.data());
        const double beta = sigma_new / sigma;
        for (std::size_t k = 0; k < d.data().size(); ++k) {
            d.data()[k] = z.data()[k] + beta * d.data()[k];
        }
        sigma = sigma_new;
    }
    return stats;
}

void subtract_pressure_gradient(const Grid2<double>& phi, const Grid2<double>& wu,
                                const Grid2<double>& wv, const Grid2<double>& p,
                                double dt_over_rho, MacGrid& vel, Grid2<int>& valid_u,
                                Grid2<int>& valid_v) {
    const int nx = phi.nx();
    const int ny = phi.ny();
    if (valid_u.nx() != nx + 1 || valid_u.ny() != ny) valid_u.assign(nx + 1, ny, 0);
    if (valid_v.nx() != nx || valid_v.ny() != ny + 1) valid_v.assign(nx, ny + 1, 0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx; ++i) {
            const double a = phi(i - 1, j);
            const double b = phi(i, j);
            if (!(wu(i, j) > 0.0) || !(a < 0.0 || b < 0.0)) continue;
            double theta = liquid_fraction(a, b);
            if (theta < kMinTheta) theta = kMinTheta;
            vel.u(i, j) -= dt_over_rho * (p(i, j) - p(i - 1, j)) / (vel.dx * theta);
            valid_u(i, j) = 1;
        }
    }
    for (int j = 1; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const double a = phi(i, j - 1);
            const double b = phi(i, j);
            if (!(wv(i, j) > 0.0) || !(a < 0.0 || b < 0.0)) continue;
            double theta = liquid_fraction(a, b);
            if (theta < kMinTheta) theta = kMinTheta;
            vel.v(i, j) -= dt_over_rho * (p(i, j) - p(i, j - 1)) / (vel.dx * theta);
            valid_v(i, j) = 1;
        }
    }
}

double max_divergence(const Grid2<double>& phi, const Grid2<double>& wu, const Grid2<double>& wv,
                      const MacGrid& vel) {
    double m = 0.0;
    for (int j = 0; j < phi.ny(); ++j) {
        for (int i = 0; i < phi.nx(); ++i) {
            if (!(phi(i, j) < 0.0)) continue;
            double d = weighted_divergence(wu, wv, vel, i, j);
            if (d < 0.0) d = -d;
            if (d > m) m = d;
        }
    }
    return m;
}

void extrapolate(Grid2<double>& f, Grid2<int>& valid, int layers) {
    const int nx = f.nx();
    const int ny = f.ny();
    Grid2<int> old;
    for (int layer = 0; layer < layers; ++layer) {
        old = valid;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                if (old(i, j) != 0) continue;
                double sum = 0.0;
                int count = 0;
                if (i > 0 && old(i - 1, j) != 0) { sum += f(i - 1, j); ++count; }
                if (i + 1 < nx && old(i + 1, j) != 0) { sum += f(i + 1, j); ++count; }
                if (j > 0 && old(i, j - 1) != 0) { sum += f(i, j - 1); ++count; }
                if (j + 1 < ny && old(i, j + 1) != 0) { sum += f(i, j + 1); ++count; }
                if (count > 0) {
                    f(i, j) = sum / static_cast<double>(count);
                    valid(i, j) = 1;
                }
            }
        }
    }
}

}  // namespace millrace
