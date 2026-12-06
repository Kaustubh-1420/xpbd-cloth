#include <doctest.h>

#include <array>
#include <cmath>

#include "xpbd/bending.hpp"

using namespace xpbd;

namespace {
const double kPi = std::acos(-1.0);

// A hinge folded by `fold` radians: edge along x, triangle A in the plane, triangle B
// rotated about the edge.
std::array<Vec3, 4> folded_hinge(double fold) {
    return {Vec3{0.0, 0.0, 0.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.3, 0.0, -0.8},
            Vec3{0.6, 0.9 * std::sin(fold), 0.9 * std::cos(fold)}};
}
}  // namespace

TEST_CASE("bending: flat hinge has angle 0; folding gives the fold angle") {
    for (double fold : {0.0, 0.3, -0.3, 1.2, -2.5}) {
        CAPTURE(fold);
        const auto x = folded_hinge(fold);
        const Dihedral d = dihedral(x[0], x[1], x[2], x[3]);
        REQUIRE(d.ok);
        CHECK(std::abs(d.theta) == doctest::Approx(std::abs(fold)).epsilon(1e-12));
    }
}

TEST_CASE("bending: analytic gradient matches finite differences") {
    for (double fold : {0.0, 0.4, -1.1, 2.0}) {
        auto x = folded_hinge(fold);
        x[2] += Vec3{0.05, 0.02, -0.01};  // break the symmetry a little
        const Dihedral d = dihedral(x[0], x[1], x[2], x[3]);
        const std::array<Vec3, 4> g{d.g0, d.g1, d.ga, d.gb};

        constexpr double h = 1e-6;
        for (std::size_t v = 0; v < 4; ++v) {
            for (int axis = 0; axis < 3; ++axis) {
                auto xp = x, xm = x;
                double* cp = axis == 0 ? &xp[v].x : axis == 1 ? &xp[v].y : &xp[v].z;
                double* cm = axis == 0 ? &xm[v].x : axis == 1 ? &xm[v].y : &xm[v].z;
                *cp += h;
                *cm -= h;
                const double fd = (dihedral(xp[0], xp[1], xp[2], xp[3]).theta -
                                   dihedral(xm[0], xm[1], xm[2], xm[3]).theta) / (2 * h);
                const double an = axis == 0 ? g[v].x : axis == 1 ? g[v].y : g[v].z;
                CAPTURE(fold);
                CAPTURE(v);
                CAPTURE(axis);
                CHECK(an == doctest::Approx(fd).epsilon(1e-6).scale(1.0));
            }
        }
    }
}

TEST_CASE("bending: angle is unchanged by rigid motion") {
    const auto x = folded_hinge(0.7);
    const double t0 = dihedral(x[0], x[1], x[2], x[3]).theta;
    const double c = std::cos(kPi / 5), s = std::sin(kPi / 5);
    auto moved = x;
    for (Vec3& p : moved) p = Vec3{c * p.x - s * p.y, s * p.x + c * p.y, p.z} + Vec3{1, 2, 3};
    CHECK(dihedral(moved[0], moved[1], moved[2], moved[3]).theta == doctest::Approx(t0));
}

TEST_CASE("bending: the tracked angle stays continuous when a fold passes 180 degrees") {
    // Fold a hinge from flat to 1.25 pi in small steps, as a simulation would.
    double tracked = 0.0;
    bool raw_jumped = false;
    double previous_raw = 0.0;
    for (int k = 0; k <= 250; ++k) {
        const double fold = 1.25 * kPi * k / 250.0;
        const auto x = folded_hinge(fold);
        const double raw = dihedral(x[0], x[1], x[2], x[3]).theta;
        if (std::abs(raw - previous_raw) > kPi) raw_jumped = true;  // known-bad: atan2 wraps
        previous_raw = raw;
        tracked = continuous_angle(raw, tracked);
        CAPTURE(fold);
        CHECK(std::abs(tracked) == doctest::Approx(fold).epsilon(1e-9).scale(1.0));
    }
    CHECK(raw_jumped);  // the raw reading does jump past pi; the tracked one does not
}
