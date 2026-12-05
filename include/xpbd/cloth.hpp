#pragma once
#include <array>
#include <cstddef>
#include <vector>

#include "xpbd/solver.hpp"

namespace xpbd {

using Triangle = std::array<std::size_t, 3>;

struct Cloth {
    Particles particles;
    std::vector<DistanceConstraint> stretch;
    std::vector<Triangle> triangles;
    std::size_t nx = 0;  // vertices along x
    std::size_t nz = 0;  // vertices along z

    std::size_t vertex(std::size_t i, std::size_t k) const { return k * nx + i; }
};

struct GridSpec {
    int quads_x = 20;
    int quads_z = 20;
    double width = 1.0;                // m, along x
    double depth = 1.0;                // m, along z
    double areal_density = 0.2;        // kg/m^2 (light cotton is roughly 0.1-0.3)
    double stretch_compliance = 0.0;   // m/N per edge; 0 = inextensible limit
};

// A flat rectangular grid in the y = 0 plane. Each quad is split into two triangles
// along the same diagonal. Every triangle edge becomes one stretch constraint.
inline Cloth make_grid(const GridSpec& g) {
    Cloth c;
    c.nx = static_cast<std::size_t>(g.quads_x) + 1;
    c.nz = static_cast<std::size_t>(g.quads_z) + 1;
    const double hx = g.width / static_cast<double>(g.quads_x);
    const double hz = g.depth / static_cast<double>(g.quads_z);

    for (std::size_t k = 0; k < c.nz; ++k)
        for (std::size_t i = 0; i < c.nx; ++i)
            c.particles.add({hx * static_cast<double>(i), 0.0, hz * static_cast<double>(k)}, 0.0);

    for (std::size_t k = 0; k + 1 < c.nz; ++k) {
        for (std::size_t i = 0; i + 1 < c.nx; ++i) {
            const std::size_t a = c.vertex(i, k), b = c.vertex(i + 1, k);
            const std::size_t d = c.vertex(i, k + 1), e = c.vertex(i + 1, k + 1);
            c.triangles.push_back({a, b, e});
            c.triangles.push_back({a, e, d});
        }
    }

    // Lumped mass: each triangle gives a third of its mass to each of its vertices.
    // Mass then comes from density x area, so total mass doesn't change with resolution.
    std::vector<double> mass(c.particles.size(), 0.0);
    for (const Triangle& t : c.triangles) {
        const Vec3& x0 = c.particles.x[t[0]];
        const double area =
            0.5 * length(cross(c.particles.x[t[1]] - x0, c.particles.x[t[2]] - x0));
        for (std::size_t v : t) mass[v] += g.areal_density * area / 3.0;
    }
    for (std::size_t v = 0; v < mass.size(); ++v) c.particles.w[v] = 1.0 / mass[v];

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

// A pin is infinite mass: zero inverse mass, so neither gravity nor constraints move it.
inline void pin(Particles& p, std::size_t v) { p.w[v] = 0.0; }

}  // namespace xpbd
