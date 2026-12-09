// The linear static solver as a reference, and XPBD checked against it.

#include <doctest.h>

#include <algorithm>
#include <vector>

#include "xpbd/scenes.hpp"
#include "xpbd/static.hpp"

using namespace xpbd;

namespace {
constexpr double kD = 4.9e-3;  // N m
constexpr double kG = 9.81;

double static_tip(const CantileverSpec& spec) {
    Cloth c = make_cantilever(spec);
    set_bending_normalised(c, kD);
    const StaticResult r = solve_static_sag(c, -kG);
    REQUIRE(r.residual < 1e-10);
    return -tip_mean(c, r.sag);
}
}  // namespace

TEST_CASE("static: staggered cantilever's gap to beam theory shrinks as the mesh is refined") {
    const CantileverSpec base{.mesh = MeshKind::Staggered};
    const double eb = euler_bernoulli_tip(base, kD, kG);
    double previous_error = 1e9;
    for (int n : {4, 8, 16, 32}) {
        CantileverSpec s = base;
        s.resolution = n;
        const double error = static_tip(s) / eb - 1.0;
        CAPTURE(n);
        CAPTURE(error);
        CHECK(error > 0.0);              // the discrete clamp makes it slightly soft
        CHECK(error < previous_error);   // and the gap closes with refinement
        previous_error = error;
    }
    CHECK(previous_error < 0.10);  // 7.7% at 32 across, closing toward ~5% (plate effect), not 0
}

TEST_CASE("static: at a fixed edge size, the gap to beam theory shrinks as the strip widens") {
    // A plate strip with free edges is softer than beam theory with D: by 1/(1 - nu^2) when
    // narrow, approaching 1 when wide. Edge length fixed at 0.05/16 m, so the mesh error is
    // the same at every width.
    double previous_ratio = 1e9;
    for (int n : {8, 16, 32, 64}) {
        const CantileverSpec s{.mesh = MeshKind::Staggered, .resolution = n, .width = n * 0.05 / 16};
        const double ratio = static_tip(s) / euler_bernoulli_tip(s, kD, kG);
        CAPTURE(s.width);
        CAPTURE(ratio);
        CHECK(ratio > 1.0);
        CHECK(ratio < previous_ratio);
        previous_ratio = ratio;
    }
}

TEST_CASE("static: converged XPBD agrees with the linear static solution") {
    const CantileverSpec spec{.mesh = MeshKind::Square, .resolution = 4};
    Cloth c = make_cantilever(spec);
    set_bending_normalised(c, kD);
    const double reference = -tip_mean(c, solve_static_sag(c, -kG).sag);

    const StepParams s{.dt = 1.0 / 2000.0, .iterations = 50, .gravity = {0.0, -kG, 0.0},
                       .damping = 20.0};
    for (int n = 0; n < 40000; ++n) {
        step(c.particles, c.stretch, c.bending, s);
        double vmax = 0.0;
        for (const Vec3& v : c.particles.v) vmax = std::max(vmax, length(v));
        if (vmax < 1e-8) break;
    }
    // Within 1%: the remainder is geometric nonlinearity (sag is ~9% of the length here).
    CHECK(tip_sag(c) == doctest::Approx(reference).epsilon(0.01).scale(0));
}
