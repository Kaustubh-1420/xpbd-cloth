#pragma once
#include <cmath>
#include <cstddef>

#include "xpbd/particles.hpp"
#include "xpbd/vec3.hpp"

namespace xpbd {

// A hinge: two triangles sharing the edge (x0, x1). Triangle A is (x0, x1, xa), triangle B
// is (x1, x0, xb), so with a consistently oriented mesh both normals agree when flat.
//
// C = theta - rest_angle, where theta is the signed dihedral angle (0 = flat), tracked
// continuously: a fold that passes 180 degrees keeps counting instead of jumping to -180.
// Constraint: Müller et al. 2007 (PBD), solved with XPBD compliance (Macklin et al. 2016).
struct BendingConstraint {
    std::size_t x0 = 0, x1 = 0;  // shared edge
    std::size_t xa = 0, xb = 0;  // opposite vertices
    double rest_angle = 0.0;
    double hinge_weight = 0.0;   // |e|^2 / (A_A + A_B) at rest; see set_bending_normalised
    double compliance = 0.0;     // 1 / (N m)
    double lambda = 0.0;
    double angle = 0.0;          // last tracked (continuous) angle; build_hinges sets it
};

// atan2 gives angles in (-pi, pi]. Shift `raw` by whole turns to the value nearest
// `previous`, so the tracked angle is continuous as long as it moves by less than pi
// between readings.
inline double continuous_angle(double raw, double previous) {
    const double two_pi = 2.0 * std::acos(-1.0);
    return raw + two_pi * std::round((previous - raw) / two_pi);
}

struct Dihedral {
    double theta = 0.0;
    Vec3 g0, g1, ga, gb;  // d theta / d x for each of the four vertices
    bool ok = false;      // false if a triangle is degenerate
};

// Signed dihedral angle and its gradient. Gradient formulas: Bridson, Marino & Fedkiw 2003,
// "Simulation of clothing with folds and wrinkles", section 4.
inline Dihedral dihedral(const Vec3& x0, const Vec3& x1, const Vec3& xa, const Vec3& xb) {
    Dihedral d;
    const Vec3 e = x1 - x0;
    const double elen = length(e);
    const Vec3 nA = cross(e, xa - x0);        // normal of (x0, x1, xa), length 2 * area
    const Vec3 nB = cross(-e, xb - x1);       // normal of (x1, x0, xb)
    const double nA2 = dot(nA, nA), nB2 = dot(nB, nB);
    if (elen < 1e-12 || nA2 < 1e-24 || nB2 < 1e-24) return d;

    const Vec3 ehat = e / elen;
    d.theta = std::atan2(dot(cross(nA, nB), ehat), dot(nA, nB));

    const Vec3 uA = nA / nA2;
    const Vec3 uB = nB / nB2;
    d.ga = -elen * uA;
    d.gb = -elen * uB;
    d.g0 = -(dot(xa - x1, ehat) * uA + dot(xb - x1, ehat) * uB);
    d.g1 = dot(xa - x0, ehat) * uA + dot(xb - x0, ehat) * uB;
    d.ok = true;
    return d;
}

inline void project_bending(Particles& p, BendingConstraint& c, double dt) {
    const Dihedral d = dihedral(p.x[c.x0], p.x[c.x1], p.x[c.xa], p.x[c.xb]);
    if (!d.ok) return;

    c.angle = continuous_angle(d.theta, c.angle);
    const double C = c.angle - c.rest_angle;
    const double denom = p.w[c.x0] * dot(d.g0, d.g0) + p.w[c.x1] * dot(d.g1, d.g1) +
                         p.w[c.xa] * dot(d.ga, d.ga) + p.w[c.xb] * dot(d.gb, d.gb);
    const double alpha_tilde = c.compliance / (dt * dt);
    if (denom + alpha_tilde < 1e-18) return;

    const double dlambda = (-C - alpha_tilde * c.lambda) / (denom + alpha_tilde);
    c.lambda += dlambda;
    p.x[c.x0] += d.g0 * (p.w[c.x0] * dlambda);
    p.x[c.x1] += d.g1 * (p.w[c.x1] * dlambda);
    p.x[c.xa] += d.ga * (p.w[c.xa] * dlambda);
    p.x[c.xb] += d.gb * (p.w[c.xb] * dlambda);
}

}  // namespace xpbd
