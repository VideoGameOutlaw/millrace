#include "millrace/solid.hpp"

#include <cmath>

namespace millrace {

Grid2<double> make_solid_phi(int nx, int ny, double dx, const std::vector<SolidShape>& shapes) {
    Grid2<double> phi(nx + 1, ny + 1, 0.0);
    const double w = static_cast<double>(nx) * dx;
    const double h = static_cast<double>(ny) * dx;
    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            const double x = static_cast<double>(i) * dx;
            const double y = static_cast<double>(j) * dx;
            double d = x;
            if (w - x < d) d = w - x;
            if (y < d) d = y;
            if (h - y < d) d = h - y;
            for (const SolidShape& s : shapes) {
                const double ex = x - s.cx;
                const double ey = y - s.cy;
                const double dist = std::sqrt(ex * ex + ey * ey);
                const double sd = s.kind == SolidShape::CircleObstacle ? dist - s.r : s.r - dist;
                if (sd < d) d = sd;
            }
            phi(i, j) = d;
        }
    }
    return phi;
}

double open_fraction(double a, double b) {
    if (a > 0.0 && b > 0.0) return 1.0;
    if (a > 0.0) return a / (a - b);
    if (b > 0.0) return b / (b - a);
    return 0.0;
}

void compute_face_weights(const Grid2<double>& solid_phi, Grid2<double>& wu, Grid2<double>& wv) {
    const int nx = solid_phi.nx() - 1;
    const int ny = solid_phi.ny() - 1;
    wu.assign(nx + 1, ny, 0.0);
    wv.assign(nx, ny + 1, 0.0);
    for (int j = 0; j < ny; ++j) {
        for (int i = 1; i < nx; ++i) {
            wu(i, j) = open_fraction(solid_phi(i, j), solid_phi(i, j + 1));
        }
    }
    for (int j = 1; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            wv(i, j) = open_fraction(solid_phi(i, j), solid_phi(i + 1, j));
        }
    }
}

double sample_nodes(const Grid2<double>& solid_phi, double dx, double x, double y) {
    return MacGrid::bilinear(solid_phi, x / dx, y / dx);
}

}  // namespace millrace
