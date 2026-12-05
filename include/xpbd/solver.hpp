#pragma once
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

#include "xpbd/vec3.hpp"

namespace xpbd {

// Particle state as "structure of arrays": one array per field rather than one array of
// particle structs. Loops that touch only positions then read only positions.
struct Particles {
    std::vector<Vec3> x;       // positions [m]
    std::vector<Vec3> v;       // velocities [m/s]
    std::vector<double> w;     // inverse masses [1/kg]; 0 means pinned (infinite mass)
    std::vector<Vec3> x_prev;  // positions at the start of the current step (scratch)

    std::size_t add(Vec3 pos, double inv_mass) {
        x.push_back(pos);
        v.push_back({});
        w.push_back(inv_mass);
        x_prev.push_back(pos);
        return x.size() - 1;
    }
    std::size_t size() const { return x.size(); }
};

// C(x_i, x_j) = |x_i - x_j| - rest_length
struct DistanceConstraint {
    std::size_t i = 0;
    std::size_t j = 0;
    double rest_length = 0.0;
    double compliance = 0.0;     // XPBD: alpha = 1/k [m/N]. Has physical units.
    double pbd_stiffness = 1.0;  // PBD only: a fraction in [0, 1]. Has no physical units.
    double lambda = 0.0;         // XPBD Lagrange multiplier, accumulated within one step
};

enum class Method { PBD, XPBD };

// A horizontal floor. Particles are kept at y >= height + offset; the offset acts as the
// cloth's contact thickness. Frictionless for now (friction is Stage 1.1).
struct Ground {
    double height = 0.0;  // m
    double offset = 0.0;  // m
};

struct StepParams {
    double dt = 1.0 / 60.0;
    int iterations = 1;
    Vec3 gravity{0.0, -9.81, 0.0};
    Method method = Method::XPBD;
    std::optional<Ground> ground;  // empty = no floor
};

// Ground contact as an inequality constraint C = y - floor >= 0, with zero compliance.
// Only violated constraints are corrected; the correction is straight up, along the
// constraint gradient (0, 1, 0). For a single particle the solve is just a clamp.
inline void project_ground(Particles& p, const Ground& g) {
    const double floor = g.height + g.offset;
    for (std::size_t k = 0; k < p.size(); ++k)
        if (p.w[k] != 0.0 && p.x[k].y < floor) p.x[k].y = floor;
}

// One constraint projection. Gradient of C: +n for particle i, -n for particle j.
inline void project_distance(Particles& p, DistanceConstraint& c, const StepParams& s) {
    const Vec3 d = p.x[c.i] - p.x[c.j];
    const double len = length(d);
    const double wsum = p.w[c.i] + p.w[c.j];
    if (len < 1e-12 || wsum == 0.0) return;

    const Vec3 n = d / len;
    const double C = len - c.rest_length;

    double dlambda = 0.0;
    if (s.method == Method::PBD) {
        // Müller et al. 2007: remove a fraction `pbd_stiffness` of the violation.
        dlambda = -c.pbd_stiffness * C / wsum;
    } else {
        // XPBD (Macklin et al. 2016, eq. 18): solve C + alpha_tilde * lambda = 0, where
        // alpha_tilde = alpha / dt^2. lambda accumulates over the iterations of one step,
        // which is what makes the converged answer independent of the iteration count.
        const double alpha_tilde = c.compliance / (s.dt * s.dt);
        dlambda = (-C - alpha_tilde * c.lambda) / (wsum + alpha_tilde);
        c.lambda += dlambda;
    }

    p.x[c.i] += n * (p.w[c.i] * dlambda);
    p.x[c.j] -= n * (p.w[c.j] * dlambda);
}

// One time step (Macklin, Müller & Chentanez 2016, Algorithm 1).
inline void step(Particles& p, std::span<DistanceConstraint> constraints, const StepParams& s) {
    // 1. Predict: explicit step under external forces. Pinned particles don't move.
    for (std::size_t k = 0; k < p.size(); ++k) {
        p.x_prev[k] = p.x[k];
        if (p.w[k] == 0.0) continue;
        p.v[k] += s.dt * s.gravity;
        p.x[k] += s.dt * p.v[k];
    }

    // 2. Project constraints, Gauss-Seidel style (each sees the previous one's result).
    for (auto& c : constraints) c.lambda = 0.0;
    for (int it = 0; it < s.iterations; ++it) {
        for (auto& c : constraints) project_distance(p, c, s);
        if (s.ground) project_ground(p, *s.ground);  // last, so a step never ends inside it
    }

    // 3. Velocities from the position change.
    for (std::size_t k = 0; k < p.size(); ++k) p.v[k] = (p.x[k] - p.x_prev[k]) / s.dt;
}

}  // namespace xpbd
