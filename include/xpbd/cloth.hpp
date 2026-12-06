#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

#include "xpbd/solver.hpp"

namespace xpbd {

using Triangle = std::array<std::size_t, 3>;

struct Cloth {
    Particles particles;
    std::vector<DistanceConstraint> stretch;
    std::vector<BendingConstraint> bending;  // empty until build_hinges is called
    std::vector<Triangle> triangles;
    std::size_t nx = 0;  // vertices along x (in row 0, for staggered meshes)
    std::size_t nz = 0;  // vertex rows along z
    std::vector<std::size_t> row_offset;  // first vertex of each row, plus one past the end

    std::size_t vertex(std::size_t i, std::size_t k) const { return row_offset[k] + i; }
    std::size_t row_size(std::size_t k) const { return row_offset[k + 1] - row_offset[k]; }
};

struct GridSpec {
    int quads_x = 20;
    int quads_z = 20;
    double width = 1.0;                // m, along x
    double depth = 1.0;                // m, along z
    double areal_density = 0.2;        // kg/m^2 (light cotton is roughly 0.1-0.3)
    double stretch_compliance = 0.0;   // m/N per edge; 0 = inextensible limit
    std::vector<double> z_rows;        // optional: z of each vertex row (quads_z + 1 values),
                                       // for graded meshes; overrides `depth` when set
};

// Lumped mass: each triangle gives a third of its mass to each of its vertices. Mass then
// comes from density x area, so total mass doesn't change with resolution.
inline void lump_mass(Cloth& c, double areal_density) {
    std::vector<double> mass(c.particles.size(), 0.0);
    for (const Triangle& t : c.triangles) {
        const Vec3& x0 = c.particles.x[t[0]];
        const double area =
            0.5 * length(cross(c.particles.x[t[1]] - x0, c.particles.x[t[2]] - x0));
        for (std::size_t v : t) mass[v] += areal_density * area / 3.0;
    }
    for (std::size_t v = 0; v < mass.size(); ++v) c.particles.w[v] = 1.0 / mass[v];
}

// A flat rectangular grid in the y = 0 plane. Each quad is split into two triangles
// along the same diagonal. Every triangle edge becomes one stretch constraint.
inline Cloth make_grid(const GridSpec& g) {
    Cloth c;
    c.nx = static_cast<std::size_t>(g.quads_x) + 1;
    c.nz = static_cast<std::size_t>(g.quads_z) + 1;
    const double hx = g.width / static_cast<double>(g.quads_x);
    const double hz = g.depth / static_cast<double>(g.quads_z);

    if (!g.z_rows.empty() && g.z_rows.size() != c.nz)
        throw std::invalid_argument("make_grid: z_rows needs quads_z + 1 values");

    for (std::size_t k = 0; k <= c.nz; ++k) c.row_offset.push_back(k * c.nx);
    for (std::size_t k = 0; k < c.nz; ++k) {
        const double z = g.z_rows.empty() ? hz * static_cast<double>(k) : g.z_rows[k];
        for (std::size_t i = 0; i < c.nx; ++i)
            c.particles.add({hx * static_cast<double>(i), 0.0, z}, 0.0);
    }

    for (std::size_t k = 0; k + 1 < c.nz; ++k) {
        for (std::size_t i = 0; i + 1 < c.nx; ++i) {
            const std::size_t a = c.vertex(i, k), b = c.vertex(i + 1, k);
            const std::size_t d = c.vertex(i, k + 1), e = c.vertex(i + 1, k + 1);
            c.triangles.push_back({a, b, e});
            c.triangles.push_back({a, e, d});
        }
    }

    lump_mass(c, g.areal_density);

    auto add_edge = [&](std::size_t a, std::size_t b) {
        c.stretch.push_back({.i = a, .j = b,
                             .rest_length = length(c.particles.x[a] - c.particles.x[b]),
                             .compliance = g.stretch_compliance});
    };
    for (std::size_t k = 0; k < c.nz; ++k)  // along x
        for (std::size_t i = 0; i + 1 < c.nx; ++i) add_edge(c.vertex(i, k), c.vertex(i + 1, k));
    for (std::size_t k = 0; k + 1 < c.nz; ++k)  // along z
        for (std::size_t i = 0; i < c.nx; ++i) add_edge(c.vertex(i, k), c.vertex(i, k + 1));
    for (std::size_t k = 0; k + 1 < c.nz; ++k)  // diagonals, matching the triangles
        for (std::size_t i = 0; i + 1 < c.nx; ++i)
            add_edge(c.vertex(i, k), c.vertex(i + 1, k + 1));

    return c;
}

struct StaggeredSpec {
    int triangles_x = 20;              // edges along x in the even rows
    double width = 1.0;                // m, along x
    double depth = 1.0;                // m, along z
    double areal_density = 0.2;        // kg/m^2
    double stretch_compliance = 0.0;   // m/N per edge
    std::vector<double> z_rows;        // optional: z of each row, overrides the row count
};

// A near-equilateral triangle mesh: rows of vertices along x, every other row shifted by
// half an edge, row spacing about (sqrt 3 / 2) x edge. The shifted rows carry an extra
// vertex at each side, so the sides stay straight (half-sized triangles there).
// Bending on this mesh is close to direction-independent, unlike a square grid.
inline Cloth make_staggered_grid(const StaggeredSpec& g) {
    Cloth c;
    const double h = g.width / static_cast<double>(g.triangles_x);
    std::vector<double> rows = g.z_rows;
    if (rows.empty()) {
        const auto n = std::max<long>(1, std::lround(g.depth / (h * std::sqrt(3.0) / 2.0)));
        for (long k = 0; k <= n; ++k)
            rows.push_back(g.depth * static_cast<double>(k) / static_cast<double>(n));
    }
    c.nz = rows.size();

    std::vector<std::vector<double>> xs(c.nz);  // x of each vertex, per row
    for (std::size_t k = 0; k < c.nz; ++k) {
        c.row_offset.push_back(c.particles.size());
        if (k % 2 == 0) {
            for (int i = 0; i <= g.triangles_x; ++i) xs[k].push_back(h * i);
        } else {
            xs[k].push_back(0.0);
            for (int i = 0; i < g.triangles_x; ++i) xs[k].push_back(h * (i + 0.5));
            xs[k].push_back(g.width);
        }
        for (double x : xs[k]) c.particles.add({x, 0.0, rows[k]}, 0.0);
    }
    c.row_offset.push_back(c.particles.size());
    c.nx = c.row_size(0);

    // Zip each pair of rows together, left to right. At each step, add the triangle whose
    // new cross edge is shorter (for evenly spaced rows that is the more equilateral one).
    // Orientation matches make_grid.
    for (std::size_t k = 0; k + 1 < c.nz; ++k) {
        const auto& lo = xs[k];
        const auto& hi = xs[k + 1];
        std::size_t i = 0, j = 0;
        while (i + 1 < lo.size() || j + 1 < hi.size()) {
            const bool advance_lo =
                j + 1 == hi.size() ||
                (i + 1 < lo.size() && std::abs(lo[i + 1] - hi[j]) <= std::abs(hi[j + 1] - lo[i]));
            if (advance_lo) {
                c.triangles.push_back({c.vertex(i, k), c.vertex(i + 1, k), c.vertex(j, k + 1)});
                ++i;
            } else {
                c.triangles.push_back({c.vertex(i, k), c.vertex(j + 1, k + 1), c.vertex(j, k + 1)});
                ++j;
            }
        }
    }

    lump_mass(c, g.areal_density);

    // One stretch constraint per unique triangle edge.
    std::map<std::pair<std::size_t, std::size_t>, bool> seen;
    for (const Triangle& t : c.triangles) {
        for (std::size_t e = 0; e < 3; ++e) {
            const std::size_t a = t[e], b = t[(e + 1) % 3];
            if (!seen.emplace(std::pair{std::min(a, b), std::max(a, b)}, true).second) continue;
            c.stretch.push_back({.i = a, .j = b,
                                 .rest_length = length(c.particles.x[a] - c.particles.x[b]),
                                 .compliance = g.stretch_compliance});
        }
    }
    return c;
}

// A pin is infinite mass: zero inverse mass, so neither gravity nor constraints move it.
inline void pin(Particles& p, std::size_t v) { p.w[v] = 0.0; }

inline double triangle_area(const Particles& p, const Triangle& t) {
    return 0.5 * length(cross(p.x[t[1]] - p.x[t[0]], p.x[t[2]] - p.x[t[0]]));
}

// One bending constraint per interior edge (an edge shared by two triangles). Records the
// rest angle and the hinge weight |e|^2 / (A_A + A_B). Compliance is set separately by
// set_bending_naive or set_bending_normalised.
inline void build_hinges(Cloth& c) {
    struct HalfEdge {
        std::size_t from, to, opposite;
        double area;
    };
    // Key: the edge's two vertices, smaller index first, so (a, b) and (b, a) match.
    std::map<std::pair<std::size_t, std::size_t>, HalfEdge> seen;
    c.bending.clear();

    for (const Triangle& t : c.triangles) {
        const double area = triangle_area(c.particles, t);
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t a = t[k], b = t[(k + 1) % 3], o = t[(k + 2) % 3];
            const std::pair<std::size_t, std::size_t> key{std::min(a, b), std::max(a, b)};
            const auto it = seen.find(key);
            if (it == seen.end()) {
                seen.emplace(key, HalfEdge{a, b, o, area});
                continue;
            }
            const HalfEdge& h = it->second;
            if (h.from != b || h.to != a)
                throw std::runtime_error("build_hinges: triangles are not consistently oriented");

            const Particles& p = c.particles;
            const double e = length(p.x[h.to] - p.x[h.from]);
            const double rest = dihedral(p.x[h.from], p.x[h.to], p.x[h.opposite], p.x[o]).theta;
            c.bending.push_back({
                .x0 = h.from, .x1 = h.to, .xa = h.opposite, .xb = o,
                .rest_angle = rest,
                .hinge_weight = e * e / (h.area + area),
                .angle = rest,
            });
        }
    }
}

// Naive: the same compliance on every hinge, whatever its size or shape.
inline void set_bending_naive(Cloth& c, double compliance) {
    for (auto& b : c.bending) b.compliance = compliance;
}

// Normalised: hinge energy E = (D / 2) * hinge_weight * (theta - rest)^2, D in N m.
//
// The published discrete-shells weight is 3|e|^2 / (A_A + A_B) (Grinspun et al. 2003;
// Wardetzky et al. 2007, eq. 7). On regular meshes it gives an effective stiffness of 3D
// for bends along the mesh rows (measured: tests/test_bending.cpp, cylinder test), so the
// weight here is divided by 3: D is then the plate bending stiffness for row-aligned bends.
// Off-axis bends and twist depend on the triangulation (square grids are anisotropic).
// XPBD energy is (1 / 2 alpha) C^2, so alpha = 1 / (D * hinge_weight).
inline void set_bending_normalised(Cloth& c, double D) {
    for (auto& b : c.bending) b.compliance = 1.0 / (D * b.hinge_weight);
}

}  // namespace xpbd
