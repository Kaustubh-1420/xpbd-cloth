// Solver-level checks: behaviour that only shows when step() runs, not in the helpers.

#include <doctest.h>

#include <algorithm>
#include <array>
#include <cmath>

#include "xpbd/solver.hpp"

using namespace xpbd;

namespace {
const double kPi = std::acos(-1.0);
}

TEST_CASE("solver: a hinge swung past 180 degrees is pulled back, not flipped over") {
    // Edge x0-x1 along x and vertex xa pinned; xb (1 kg, 0.9 m from the edge) swings around
    // the edge, held on its circle by two rigid distance constraints. Flat rest angle, so
    // the bending constraint is a torsional spring k = 1/compliance on the fold angle.
    const double fold0 = 0.8 * kPi;
    const double r = 0.9, inertia = 1.0 * r * r, k = 1.0;
    // Energy sets the turning point: I w0^2 = k (fold_max^2 - fold0^2), fold_max = 1.1 pi.
    const double fold_max = 1.1 * kPi;
    const double w0 = std::sqrt(k * (fold_max * fold_max - fold0 * fold0) / inertia);

    Particles p;
    p.add({0.0, 0.0, 0.0}, 0.0);
    p.add({1.0, 0.0, 0.0}, 0.0);
    p.add({0.3, 0.0, -0.8}, 0.0);
    p.add({0.6, r * std::sin(fold0), r * std::cos(fold0)}, 1.0);
    p.v[3] = Vec3{0.0, r * std::cos(fold0), -r * std::sin(fold0)} * w0;  // folding further

    std::array<DistanceConstraint, 2> rods{{
        {.i = 3, .j = 0, .rest_length = length(p.x[3] - p.x[0])},
        {.i = 3, .j = 1, .rest_length = length(p.x[3] - p.x[1])},
    }};
    const double theta0 = dihedral(p.x[0], p.x[1], p.x[2], p.x[3]).theta;
    std::array<BendingConstraint, 1> hinge{{
        {.x0 = 0, .x1 = 1, .xa = 2, .xb = 3, .compliance = 1.0 / k, .angle = theta0},
    }};
    REQUIRE(std::abs(theta0) == doctest::Approx(fold0).epsilon(1e-9).scale(0));

    // Track the fold from the geometry, independently of the constraint's own state.
    const StepParams s{.dt = 1e-3, .iterations = 10, .gravity = {0.0, 0.0, 0.0}};
    double tracked = theta0, peak = 0.0, after_peak_min = 1e9;
    for (int n = 0; n < 4000; ++n) {
        step(p, rods, hinge, s);
        tracked = continuous_angle(dihedral(p.x[0], p.x[1], p.x[2], p.x[3]).theta, tracked);
        const double fold = std::abs(tracked);
        if (fold > peak) {
            peak = fold;
            after_peak_min = fold;
        }
        after_peak_min = std::min(after_peak_min, fold);
    }
    CAPTURE(peak / kPi);
    CAPTURE(after_peak_min / kPi);
    CHECK(peak > kPi);                      // it did fold past 180 degrees
    CHECK(peak < 1.15 * kPi);               // turned back near the energy bound (1.1 pi)
    CHECK(after_peak_min < 0.5 * kPi);      // and swung back toward flat
}

TEST_CASE("solver: velocity damping decays a free particle by (1 - c dt) per step") {
    Particles p;
    p.add({0.0, 0.0, 0.0}, 1.0);
    p.v[0] = {2.0, 0.0, 0.0};
    const StepParams s{.dt = 1e-3, .iterations = 1, .gravity = {0.0, 0.0, 0.0}, .damping = 5.0};
    constexpr int steps = 200;
    for (int n = 0; n < steps; ++n) step(p, std::span<DistanceConstraint>{}, s);
    const double expected = 2.0 * std::pow(1.0 - 5.0 * 1e-3, steps);  // 0.734 m/s
    CHECK(p.v[0].x == doctest::Approx(expected).epsilon(1e-12).scale(0));
}
