#pragma once
#include <algorithm>
#include <cmath>
#include <span>

#include "xpbd/bending.hpp"
#include "xpbd/solver.hpp"

namespace xpbd {

// Constraint residual of the last step: XPBD solves h(x, lambda) = C(x) + alpha_tilde * lambda
// = 0 for every constraint (Macklin et al. 2016, eq. 10). After a step, the lambdas are still
// stored in the constraints, so h can be evaluated at the final positions. h = 0 means the
// step's constraint equations are solved. Stretch residuals are divided by the rest length
// (dimensionless, like a strain); bending residuals are in radians.
//
// Only valid right after step(), with the same dt, before the next step resets lambda.
struct Residual {
    double stretch_rms = 0.0;
    double stretch_max = 0.0;
    double bending_rms = 0.0;  // rad
    double bending_max = 0.0;  // rad
};

inline Residual constraint_residual(const Particles& p,
                                    std::span<const DistanceConstraint> stretch,
                                    std::span<const BendingConstraint> bending, double dt) {
    Residual r;
    const double inv_dt2 = 1.0 / (dt * dt);
    for (const auto& c : stretch) {
        const double C = length(p.x[c.i] - p.x[c.j]) - c.rest_length;
        const double h = (C + c.compliance * inv_dt2 * c.lambda) / c.rest_length;
        r.stretch_rms += h * h;
        r.stretch_max = std::max(r.stretch_max, std::abs(h));
    }
    for (const auto& b : bending) {
        const Dihedral d = dihedral(p.x[b.x0], p.x[b.x1], p.x[b.xa], p.x[b.xb]);
        if (!d.ok) continue;
        const double C = continuous_angle(d.theta, b.angle) - b.rest_angle;
        const double h = C + b.compliance * inv_dt2 * b.lambda;
        r.bending_rms += h * h;
        r.bending_max = std::max(r.bending_max, std::abs(h));
    }
    if (!stretch.empty()) r.stretch_rms = std::sqrt(r.stretch_rms / static_cast<double>(stretch.size()));
    if (!bending.empty()) r.bending_rms = std::sqrt(r.bending_rms / static_cast<double>(bending.size()));
    return r;
}

}  // namespace xpbd
