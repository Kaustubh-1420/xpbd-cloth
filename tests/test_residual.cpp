#include <doctest.h>

#include <array>

#include "xpbd/cloth.hpp"
#include "xpbd/residual.hpp"

using namespace xpbd;

TEST_CASE("residual: a single constraint is solved exactly in one iteration") {
    Particles p;
    p.add({0.0, 0.0, 0.0}, 0.0);
    p.add({0.0, -1.0, 0.0}, 10.0);
    std::array<DistanceConstraint, 1> c{{{.i = 0, .j = 1, .rest_length = 1.0, .compliance = 1e-3}}};
    const StepParams s{.dt = 1.0 / 240.0, .iterations = 1};
    for (int n = 0; n < 100; ++n) {
        step(p, c, s);
        CHECK(constraint_residual(p, c, {}, s.dt).stretch_max < 1e-12);
    }
}

TEST_CASE("residual: on a cloth it shrinks as iterations increase") {
    double previous = 1e9;
    for (int iterations : {1, 4, 16, 64}) {
        Cloth c = make_staggered_grid({.triangles_x = 10, .stretch_compliance = 1e-5});
        pin(c.particles, c.vertex(0, 0));
        pin(c.particles, c.vertex(c.row_size(0) - 1, 0));
        build_hinges(c);
        set_bending_normalised(c, 5e-5);
        const StepParams s{.dt = 1.0 / 1200.0, .iterations = iterations};
        for (int n = 0; n < 300; ++n) step(c.particles, c.stretch, c.bending, s);  // mid-swing
        const Residual r = constraint_residual(c.particles, c.stretch, c.bending, s.dt);
        CAPTURE(iterations);
        CAPTURE(r.stretch_rms);
        CHECK(r.stretch_rms < previous);
        previous = r.stretch_rms;
    }
}
