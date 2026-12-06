#pragma once
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "xpbd/cloth.hpp"

namespace xpbd {

// Small-deflection static sag of a flat cloth (in the y = 0 plane, all hinges flat at rest)
// under gravity along y, from bending alone: in-plane motion is neglected.
//
// Linearising each hinge angle about the flat state, theta ~ g . u, where u holds the
// vertical displacements of its four vertices and g the y-components of d theta / d x.
// The bending energy sum (1 / 2 alpha) theta^2 becomes (1/2) u^T K u with
//     K = sum over hinges of (1 / alpha) g g^T,
// and equilibrium is K u = f, f = m g_y per vertex. Pinned vertices have u = 0.
// Solved by conjugate gradients, applying K hinge by hinge (no matrix is stored).
//
// This is an independent reference for XPBD at rest: same energy, no time stepping.
struct StaticResult {
    std::vector<double> sag;  // vertical displacement per vertex [m]
    int iterations = 0;
    double residual = 0.0;    // |K u - f| / |f|
};

inline StaticResult solve_static_sag(const Cloth& c, double gravity_y, double tolerance = 1e-12,
                                     int max_iterations = 100000) {
    const Particles& p = c.particles;
    const std::size_t n = p.size();

    struct Hinge {
        std::size_t v[4];
        double g[4];
        double stiffness;  // 1 / alpha
    };
    std::vector<Hinge> hinges;
    for (const auto& b : c.bending) {
        if (b.compliance <= 0.0) throw std::invalid_argument("solve_static_sag: rigid hinge");
        if (std::abs(b.rest_angle) > 1e-12)
            throw std::invalid_argument("solve_static_sag: needs a flat rest state");
        const Dihedral d = dihedral(p.x[b.x0], p.x[b.x1], p.x[b.xa], p.x[b.xb]);
        hinges.push_back({{b.x0, b.x1, b.xa, b.xb}, {d.g0.y, d.g1.y, d.ga.y, d.gb.y},
                          1.0 / b.compliance});
    }

    auto apply_K = [&](const std::vector<double>& u, std::vector<double>& out) {
        std::fill(out.begin(), out.end(), 0.0);
        for (const Hinge& h : hinges) {
            double gu = 0.0;
            for (int k = 0; k < 4; ++k) gu += h.g[k] * u[h.v[k]];
            for (int k = 0; k < 4; ++k) out[h.v[k]] += h.stiffness * h.g[k] * gu;
        }
        for (std::size_t i = 0; i < n; ++i)
            if (p.w[i] == 0.0) out[i] = 0.0;  // pinned: remove the row
    };
    auto dot_free = [&](const std::vector<double>& a, const std::vector<double>& b) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            if (p.w[i] != 0.0) s += a[i] * b[i];
        return s;
    };

    std::vector<double> f(n, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        if (p.w[i] != 0.0) f[i] = gravity_y / p.w[i];

    // Conjugate gradients on the free vertices, starting from u = 0.
    StaticResult r;
    r.sag.assign(n, 0.0);
    std::vector<double> res = f, dir = f, Kd(n);
    const double f_norm = std::sqrt(dot_free(f, f));
    double rr = dot_free(res, res);
    for (r.iterations = 0; r.iterations < max_iterations; ++r.iterations) {
        if (std::sqrt(rr) <= tolerance * f_norm) break;
        apply_K(dir, Kd);
        const double step = rr / dot_free(dir, Kd);
        for (std::size_t i = 0; i < n; ++i) {
            r.sag[i] += step * dir[i];
            res[i] -= step * Kd[i];
        }
        const double rr_new = dot_free(res, res);
        for (std::size_t i = 0; i < n; ++i) dir[i] = res[i] + (rr_new / rr) * dir[i];
        rr = rr_new;
    }
    r.residual = std::sqrt(rr) / f_norm;
    return r;
}

}  // namespace xpbd
