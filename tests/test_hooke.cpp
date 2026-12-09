// Analytic test: Hooke's law for a hanging mass.
//
// A bob of mass m hangs from a pinned anchor by one distance constraint of compliance
// alpha (= 1/k). At rest the spring force balances gravity, k * stretch = m * g, so
//
//     stretch = m * g * alpha
//
// That answer contains no time step and no iteration count. A correct solver must hit it
// at every dt and every iteration count. Plain PBD is the known-bad case: its stiffness
// is a unitless fraction, so the stretch it settles at depends on dt and iterations.

#include <doctest.h>

#include <array>
#include <cmath>

#include "xpbd/solver.hpp"

using namespace xpbd;

namespace {

constexpr double kMass = 0.1;         // kg
constexpr double kCompliance = 1e-3;  // m/N, i.e. k = 1000 N/m
constexpr double kRest = 1.0;         // m
constexpr double kG = 9.81;           // m/s^2
constexpr double kSimTime = 10.0;     // s, long enough to settle at every dt below

constexpr std::array<double, 3> kDts{1.0 / 60.0, 1.0 / 240.0, 1.0 / 1000.0};
constexpr std::array<int, 3> kIterations{1, 4, 20};

constexpr double expected_stretch() { return kMass * kG * kCompliance; }

// Simulate until settled and return the final stretch.
double hanging_stretch(Method method, double dt, int iterations, double pbd_stiffness) {
    Particles p;
    p.add({0.0, 0.0, 0.0}, 0.0);           // anchor, pinned
    p.add({0.0, -kRest, 0.0}, 1.0 / kMass);  // bob, starts at rest length

    std::array<DistanceConstraint, 1> cons{{
        {.i = 0, .j = 1, .rest_length = kRest, .compliance = kCompliance,
         .pbd_stiffness = pbd_stiffness},
    }};
    const StepParams s{.dt = dt, .iterations = iterations, .gravity = {0.0, -kG, 0.0},
                       .method = method};

    const long steps = std::lround(kSimTime / dt);
    for (long n = 0; n < steps; ++n) step(p, cons, s);
    return length(p.x[1] - p.x[0]) - kRest;
}

// Give PBD its best chance: choose the stiffness that makes it exactly right at ONE
// setting (the first dt, 1 iteration). At steady state each step gravity adds g*dt^2 of
// stretch and one projection removes a fraction k of it:
//     C = (1 - k) * (C + g*dt^2)   =>   k = g*dt^2 / (C + g*dt^2)
double pbd_stiffness_tuned_at(double dt) {
    const double gdt2 = kG * dt * dt;
    return gdt2 / (expected_stretch() + gdt2);
}

void check_hooke(Method method) {
    const double k_pbd = pbd_stiffness_tuned_at(kDts[0]);
    for (double dt : kDts) {
        for (int iterations : kIterations) {
            CAPTURE(dt);
            CAPTURE(iterations);
            const double stretch = hanging_stretch(method, dt, iterations, k_pbd);
            CHECK(stretch == doctest::Approx(expected_stretch()).epsilon(1e-6).scale(0));
        }
    }
}

}  // namespace

// Known-bad, kept on purpose: this test must FAIL. If PBD ever passes, the test has
// stopped being able to tell a correct solver from a broken one.
TEST_CASE("Hooke: PBD (known-bad) stretch = m*g*alpha at every dt and iteration count"
          * doctest::should_fail()) {
    check_hooke(Method::PBD);
}

TEST_CASE("Hooke: XPBD stretch = m*g*alpha at every dt and iteration count") {
    check_hooke(Method::XPBD);
}
