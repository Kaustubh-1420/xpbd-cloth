#pragma once
#include <span>

#include "xpbd/solver.hpp"

namespace xpbd {

struct Energy {
    double kinetic = 0.0;  // J
    double gravity = 0.0;  // J, zero at the origin
    double elastic = 0.0;  // J, stretch
    double bending = 0.0;  // J
    double total() const { return kinetic + gravity + elastic + bending; }
};

// The energy ledger. Pinned particles (w = 0) have infinite mass and don't move, so they
// are left out. Elastic energy of a compliant constraint is C^2 / (2 alpha), the XPBD
// potential U = (1/2) C^T alpha^-1 C (Macklin et al. 2016, eq. 3). It is undefined for
// alpha = 0 (perfectly rigid), so those constraints are skipped.
inline Energy compute_energy(const Particles& p, std::span<const DistanceConstraint> constraints,
                             const Vec3& gravity) {
    Energy e;
    for (std::size_t k = 0; k < p.size(); ++k) {
        if (p.w[k] == 0.0) continue;
        const double m = 1.0 / p.w[k];
        e.kinetic += 0.5 * m * dot(p.v[k], p.v[k]);
        e.gravity -= m * dot(gravity, p.x[k]);
    }
    for (const auto& c : constraints) {
        if (c.compliance <= 0.0) continue;
        const double C = length(p.x[c.i] - p.x[c.j]) - c.rest_length;
        e.elastic += C * C / (2.0 * c.compliance);
    }
    return e;
}

// Bending energy (theta - rest)^2 / (2 alpha), summed over hinges.
inline double bending_energy(const Particles& p, std::span<const BendingConstraint> hinges) {
    double E = 0.0;
    for (const auto& b : hinges) {
        if (b.compliance <= 0.0) continue;
        const Dihedral d = dihedral(p.x[b.x0], p.x[b.x1], p.x[b.xa], p.x[b.xb]);
        if (!d.ok) continue;
        const double C = continuous_angle(d.theta, b.angle) - b.rest_angle;
        E += C * C / (2.0 * b.compliance);
    }
    return E;
}

inline Energy compute_energy(const Particles& p, std::span<const DistanceConstraint> constraints,
                             std::span<const BendingConstraint> hinges, const Vec3& gravity) {
    Energy e = compute_energy(p, constraints, gravity);
    e.bending = bending_energy(p, hinges);
    return e;
}

}  // namespace xpbd
