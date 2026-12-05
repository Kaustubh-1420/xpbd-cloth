#include <doctest.h>

#include <algorithm>
#include <cmath>

#include "xpbd/cloth.hpp"

using namespace xpbd;

namespace {
constexpr Ground kGround{.height = 0.0, .offset = 0.01};
constexpr double kFloor = kGround.height + kGround.offset;
}  // namespace

TEST_CASE("ground: a dropped particle lands, never goes below the floor, and doesn't bounce") {
    Particles p;
    p.add({0.0, 1.0, 0.0}, 1.0);
    const StepParams s{.dt = 1.0 / 600.0, .iterations = 1, .ground = kGround};

    bool landed = false;
    for (int n = 0; n < 1200; ++n) {  // 2 s; free fall from 1 m takes ~0.45 s
        step(p, std::span<DistanceConstraint>{}, s);
        CHECK(p.x[0].y >= kFloor);
        if (p.x[0].y == kFloor) landed = true;
        if (landed) CHECK(p.x[0].y == kFloor);  // once down, it stays down: no bounce
    }
    CHECK(landed);
    CHECK(p.v[0].y == 0.0);  // at rest on the floor, exactly
}

TEST_CASE("ground: a tilted cloth dropped on the floor never penetrates and comes to rest flat") {
    Cloth c = make_grid({.quads_x = 10, .quads_z = 10});
    // Tilt 30 degrees about the x axis and lift, so one edge lands first.
    const double angle = 30.0 * std::acos(-1.0) / 180.0;
    for (Vec3& x : c.particles.x) x = {x.x, 0.6 + x.z * std::sin(angle), x.z * std::cos(angle)};

    const StepParams s{.dt = 1.0 / 1200.0, .iterations = 1, .ground = kGround};
    double lowest = 1e9;
    for (int n = 0; n < 6000; ++n) {  // 5 s
        step(c.particles, c.stretch, s);
        for (const Vec3& x : c.particles.x) lowest = std::min(lowest, x.y);
    }
    CHECK(lowest >= kFloor);  // never inside the floor, at any step

    double highest = -1e9;
    for (const Vec3& x : c.particles.x) highest = std::max(highest, x.y);
    CHECK(highest == doctest::Approx(kFloor).epsilon(1e-6));  // lying flat at the end
}
