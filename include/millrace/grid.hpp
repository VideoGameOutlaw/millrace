// Dense 2D arrays and the staggered (MAC) velocity grid.
#pragma once

#include <cstddef>
#include <vector>

namespace millrace {

template <class T>
class Grid2 {
public:
    Grid2() = default;
    Grid2(int nx, int ny, T value = T()) { assign(nx, ny, value); }

    void assign(int nx, int ny, T value) {
        nx_ = nx;
        ny_ = ny;
        a_.assign(static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny), value);
    }
    void fill(T value) { a_.assign(a_.size(), value); }

    int nx() const { return nx_; }
    int ny() const { return ny_; }
    bool inside(int i, int j) const { return i >= 0 && j >= 0 && i < nx_ && j < ny_; }

    T& operator()(int i, int j) { return a_[index(i, j)]; }
    const T& operator()(int i, int j) const { return a_[index(i, j)]; }

    std::vector<T>& data() { return a_; }
    const std::vector<T>& data() const { return a_; }

private:
    std::size_t index(int i, int j) const {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx_) +
               static_cast<std::size_t>(i);
    }
    int nx_ = 0;
    int ny_ = 0;
    std::vector<T> a_;
};

// Position of a sample point inside a 1D lattice of n points: the lower index
// and the fraction towards the next point. Points outside are clamped.
struct Cell {
    int i;
    double f;
};

inline Cell locate(double g, int n) {
    if (!(g > 0.0)) g = 0.0;
    const double hi = static_cast<double>(n - 1);
    if (g > hi) g = hi;
    int i = static_cast<int>(g);
    if (i > n - 2) i = n - 2;
    Cell c;
    c.i = i;
    c.f = g - static_cast<double>(i);
    return c;
}

// Staggered grid over [0, nx*dx] x [0, ny*dx].
// u lives on vertical faces at (i*dx, (j+0.5)*dx), size (nx+1) x ny.
// v lives on horizontal faces at ((i+0.5)*dx, j*dx), size nx x (ny+1).
struct MacGrid {
    int nx = 0;
    int ny = 0;
    double dx = 1.0;
    Grid2<double> u;
    Grid2<double> v;

    MacGrid() = default;
    MacGrid(int nx_, int ny_, double dx_)
        : nx(nx_), ny(ny_), dx(dx_), u(nx_ + 1, ny_, 0.0), v(nx_, ny_ + 1, 0.0) {}

    double sample_u(double x, double y) const {
        return bilinear(u, x / dx, y / dx - 0.5);
    }
    double sample_v(double x, double y) const {
        return bilinear(v, x / dx - 0.5, y / dx);
    }

    static double bilinear(const Grid2<double>& f, double gx, double gy) {
        const Cell cx = locate(gx, f.nx());
        const Cell cy = locate(gy, f.ny());
        const double a = f(cx.i, cy.i) * (1.0 - cx.f) + f(cx.i + 1, cy.i) * cx.f;
        const double b = f(cx.i, cy.i + 1) * (1.0 - cx.f) + f(cx.i + 1, cy.i + 1) * cx.f;
        return a * (1.0 - cy.f) + b * cy.f;
    }
};

}  // namespace millrace
