#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "xpbd/cloth.hpp"

namespace xpbd {

// A cantilevered strip: free length along z, width along x, clamped by pinning the first
// two vertex rows (z = -first spacing and z = 0), which also fixes the slope.
enum class MeshKind { Square, Staggered };

struct CantileverSpec {
    MeshKind mesh = MeshKind::Staggered;
    int resolution = 8;          // square: quads along the length; staggered: triangles across
    double grading = 1.0;        // free rows at z = L (k / n)^grading; 1 = uniform
    double length = 0.10;        // m
    double width = 0.05;         // m
    double areal_density = 0.2;  // kg/m^2
};

inline Cloth make_cantilever(const CantileverSpec& s) {
    // Number of free rows: square grids use the resolution directly; staggered meshes pick
    // the count that makes triangles near-equilateral.
    int n = s.resolution;
    if (s.mesh == MeshKind::Staggered) {
        const double h = s.width / s.resolution;
        n = std::max(1, static_cast<int>(std::lround(s.length / (h * std::sqrt(3.0) / 2.0))));
    }
    std::vector<double> rows;
    for (int k = 0; k <= n; ++k) rows.push_back(s.length * std::pow(double(k) / n, s.grading));
    rows.insert(rows.begin(), -rows[1]);

    Cloth c = s.mesh == MeshKind::Square
                  ? make_grid({.quads_x = std::max(1, s.resolution / 2), .quads_z = n + 1,
                               .width = s.width, .areal_density = s.areal_density,
                               .z_rows = rows})
                  : make_staggered_grid({.triangles_x = s.resolution, .width = s.width,
                                         .areal_density = s.areal_density, .z_rows = rows});
    for (std::size_t k : {std::size_t{0}, std::size_t{1}})
        for (std::size_t i = 0; i < c.row_size(k); ++i) pin(c.particles, c.vertex(i, k));
    build_hinges(c);
    return c;
}

// Mean of a per-vertex quantity over the last (tip) row.
inline double tip_mean(const Cloth& c, const std::vector<double>& per_vertex) {
    const std::size_t k = c.nz - 1;
    double sum = 0.0;
    for (std::size_t i = 0; i < c.row_size(k); ++i) sum += per_vertex[c.vertex(i, k)];
    return sum / static_cast<double>(c.row_size(k));
}

inline double tip_sag(const Cloth& c) {
    std::vector<double> y(c.particles.size());
    for (std::size_t v = 0; v < y.size(); ++v) y[v] = -c.particles.x[v].y;
    return tip_mean(c, y);
}

// Roll a flat cloth (y = 0 plane) onto a cylinder of curvature `kappa`, bending along the
// in-plane direction at `angle_deg` from the z axis, about the point (cx, cz). An isometry:
// no edge changes length, so only bending energy is stored. A plate of stiffness D then
// holds exactly (D / 2) kappa^2 per unit area.
inline void roll_onto_cylinder(Cloth& c, double kappa, double angle_deg, double cx, double cz) {
    const double phi = angle_deg * std::acos(-1.0) / 180.0;
    const double ux = std::sin(phi), uz = std::cos(phi);  // bending direction
    for (Vec3& x : c.particles.x) {
        const double s = (x.x - cx) * ux + (x.z - cz) * uz;   // along the bend
        const double t = -(x.x - cx) * uz + (x.z - cz) * ux;  // along the cylinder axis
        const double a = std::sin(kappa * s) / kappa;
        x = {a * ux - t * uz + cx, (1.0 - std::cos(kappa * s)) / kappa, a * uz + t * ux + cz};
    }
}

// Euler-Bernoulli small-deflection tip sag of a uniformly loaded cantilever strip.
inline double euler_bernoulli_tip(const CantileverSpec& s, double D, double g) {
    return s.areal_density * g * std::pow(s.length, 4) / (8.0 * D);
}

}  // namespace xpbd
