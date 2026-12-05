// Solid geometry as a signed distance sampled on grid nodes (positive in the
// open region), and the open fraction of every face derived from it.
#pragma once

#include <vector>

#include "millrace/grid.hpp"

namespace millrace {

struct SolidShape {
    enum Kind { CircleObstacle, CircleContainer };
    Kind kind;
    double cx;
    double cy;
    double r;
};

// Nodal signed distance, size (nx+1) x (ny+1): the box walls on the domain
// boundary combined with the given shapes.
Grid2<double> make_solid_phi(int nx, int ny, double dx, const std::vector<SolidShape>& shapes);

// Fraction of a segment that is open, given the solid distance at its ends.
double open_fraction(double a, double b);

// Face weights in [0, 1]: the open fraction of each face. Faces on the domain
// boundary are always closed.
void compute_face_weights(const Grid2<double>& solid_phi, Grid2<double>& wu, Grid2<double>& wv);

// Bilinear sample of the nodal distance at a point.
double sample_nodes(const Grid2<double>& solid_phi, double dx, double x, double y);

}  // namespace millrace
