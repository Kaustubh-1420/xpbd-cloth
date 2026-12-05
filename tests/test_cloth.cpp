#include <doctest.h>

#include <algorithm>

#include "xpbd/cloth.hpp"

using namespace xpbd;

TEST_CASE("grid: vertex, triangle and edge counts") {
    const Cloth c = make_grid({.quads_x = 4, .quads_z = 3});
    CHECK(c.particles.size() == 5 * 4);
    CHECK(c.triangles.size() == 2 * 4 * 3);
    // along x + along z + diagonals
    CHECK(c.stretch.size() == 4 * 4 + 5 * 3 + 4 * 3);
}

TEST_CASE("hinges: one per interior edge, all flat at rest") {
    Cloth c = make_grid({.quads_x = 4, .quads_z = 3});
    build_hinges(c);
    const std::size_t edges = c.stretch.size();
    const std::size_t boundary = 2 * 4 + 2 * 3;
    CHECK(c.bending.size() == edges - boundary);
    for (const auto& b : c.bending) CHECK(b.rest_angle == doctest::Approx(0.0));
}

TEST_CASE("grid: total mass = areal density x area, at any resolution") {
    for (int q : {1, 4, 16, 64}) {
        CAPTURE(q);
        const Cloth c = make_grid({.quads_x = q, .quads_z = q, .width = 2.0, .depth = 0.5,
                                   .areal_density = 0.3});
        double total = 0.0;
        for (double w : c.particles.w) total += 1.0 / w;
        CHECK(total == doctest::Approx(0.3 * 2.0 * 0.5).epsilon(1e-12));
    }
}

TEST_CASE("pins: a pinned vertex never moves") {
    Cloth c = make_grid({.quads_x = 8, .quads_z = 8});
    const std::size_t a = c.vertex(0, 0), b = c.vertex(c.nx - 1, 0);
    pin(c.particles, a);
    pin(c.particles, b);
    const Vec3 xa = c.particles.x[a], xb = c.particles.x[b];

    // Track how low the middle of the free edge gets. (Not its height at the end: with no
    // damping the cloth swings like a pendulum and can be back near y = 0 at any moment.)
    const std::size_t free_mid = c.vertex(4, 8);
    double lowest = 0.0;
    const StepParams s{.dt = 1.0 / 600.0, .iterations = 1};
    for (int n = 0; n < 600; ++n) {
        step(c.particles, c.stretch, s);
        lowest = std::min(lowest, c.particles.x[free_mid].y);
    }

    CHECK(c.particles.x[a].x == xa.x);
    CHECK(c.particles.x[a].y == xa.y);
    CHECK(c.particles.x[a].z == xa.z);
    CHECK(c.particles.x[b].x == xb.x);
    CHECK(c.particles.x[b].y == xb.y);
    CHECK(c.particles.x[b].z == xb.z);
    // ...and the rest of the cloth did fall: the free edge swings down past half its length.
    CHECK(lowest < -0.5);
}
