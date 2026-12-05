// Ledger checks on hand-built states, each with an answer worked out by hand.

#include <doctest.h>

#include <array>

#include "xpbd/energy.hpp"

using namespace xpbd;

namespace {
const Vec3 kGravity{0.0, -9.81, 0.0};
}

TEST_CASE("energy: kinetic = 1/2 m v^2") {
    Particles p;
    p.add({0.0, 0.0, 0.0}, 0.5);  // m = 2 kg
    p.v[0] = {3.0, 0.0, 4.0};     // |v| = 5 m/s
    CHECK(compute_energy(p, {}, kGravity).kinetic == doctest::Approx(0.5 * 2.0 * 25.0));
}

TEST_CASE("energy: gravity = m g h") {
    Particles p;
    p.add({0.0, 2.0, 0.0}, 0.25);  // m = 4 kg at h = 2 m
    CHECK(compute_energy(p, {}, kGravity).gravity == doctest::Approx(4.0 * 9.81 * 2.0));
}

TEST_CASE("energy: elastic = C^2 / (2 alpha), and rigid constraints are skipped") {
    Particles p;
    p.add({0.0, 0.0, 0.0}, 1.0);
    p.add({1.2, 0.0, 0.0}, 1.0);  // rest 1.0, so C = 0.2
    std::array<DistanceConstraint, 2> cons{{
        {.i = 0, .j = 1, .rest_length = 1.0, .compliance = 0.01},
        {.i = 0, .j = 1, .rest_length = 1.0, .compliance = 0.0},
    }};
    CHECK(compute_energy(p, cons, kGravity).elastic == doctest::Approx(0.04 / 0.02));
}

TEST_CASE("energy: pinned particles count for nothing") {
    Particles p;
    p.add({0.0, 5.0, 0.0}, 0.0);
    p.v[0] = {1.0, 1.0, 1.0};
    const Energy e = compute_energy(p, {}, kGravity);
    CHECK(e.kinetic == 0.0);
    CHECK(e.gravity == 0.0);
}
