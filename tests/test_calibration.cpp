// Bending calibration against plate theory, with no solver involved.
//
// Bend a flat square of cloth onto a cylinder of curvature k, bending along the mesh rows.
// A plate of stiffness D stores E = (D / 2) k^2 * area. The hinge energies summed over the
// mesh should match that, at any resolution and for any spacing of the rows.
//
// Known-bad: naive bending (one compliance for every hinge), tuned to be right on a uniform
// mesh. On a graded mesh its hinges are mis-sized and the energy comes out wrong.

#include <doctest.h>

#include <cmath>
#include <vector>

#include "xpbd/cloth.hpp"
#include "xpbd/energy.hpp"

using namespace xpbd;

namespace {

constexpr double kD = 1.0;     // N m
constexpr double kK = 2.0;     // 1/m, curvature of the cylinder
constexpr double kSize = 0.1;  // m, side of the square

// Rows at z = size * (k / q)^grading: grading 1 is uniform, 2 is fine near z = 0.
Cloth bent_square(int q, double grading) {
    std::vector<double> rows;
    for (int k = 0; k <= q; ++k) rows.push_back(kSize * std::pow(double(k) / q, grading));
    Cloth c = make_grid({.quads_x = q, .quads_z = q, .width = kSize, .z_rows = rows});
    build_hinges(c);
    // Roll onto the cylinder: an isometry (no stretching), curvature kK along z.
    for (Vec3& x : c.particles.x) {
        const double z = x.z;
        x.z = std::sin(kK * z) / kK;
        x.y = (1.0 - std::cos(kK * z)) / kK;
    }
    return c;
}

double energy_ratio(const Cloth& c) {
    const double plate = 0.5 * kD * kK * kK * kSize * kSize;
    return bending_energy(c.particles, c.bending) / plate;
}

}  // namespace

TEST_CASE("calibration: normalised bending matches plate theory on a cylinder") {
    for (int q : {16, 32, 64}) {
        Cloth c = bent_square(q, 1.0);
        set_bending_normalised(c, kD);
        CAPTURE(q);
        // The two boundary rows have no hinges, so a strip of width h/2 at each end stores
        // nothing: the sum falls short by exactly 1/q.
        CHECK(energy_ratio(c) == doctest::Approx(1.0 - 1.0 / q).epsilon(1e-3).scale(0));
    }
}

TEST_CASE("calibration: normalised bending is unchanged by grading the rows") {
    for (int q : {16, 64}) {
        Cloth uniform = bent_square(q, 1.0);
        Cloth graded = bent_square(q, 2.0);
        set_bending_normalised(uniform, kD);
        set_bending_normalised(graded, kD);
        CAPTURE(q);
        CHECK(energy_ratio(graded) == doctest::Approx(energy_ratio(uniform)).epsilon(0.01).scale(0));
    }
}

TEST_CASE("calibration: naive bending (known-bad) is wrong on a graded mesh") {
    // Naive tuned so that it equals normalised on a uniform square mesh (hinge weight 1 there).
    const double naive_compliance = 1.0 / kD;
    for (int q : {16, 64}) {
        Cloth uniform = bent_square(q, 1.0);
        Cloth graded = bent_square(q, 2.0);
        set_bending_naive(uniform, naive_compliance);
        set_bending_naive(graded, naive_compliance);
        CAPTURE(q);
        CHECK(energy_ratio(uniform) == doctest::Approx(1.0 - 1.0 / q).epsilon(1e-3).scale(0));
        CHECK(energy_ratio(graded) > 1.15);  // more than 15% too stiff
    }
}

namespace {

// Roll a flat square onto a cylinder whose bending direction makes angle `deg` with the
// mesh's z axis (an isometry), and return bending energy / plate energy.
double direction_ratio(Cloth c, double deg) {
    build_hinges(c);
    set_bending_normalised(c, kD);
    const double phi = deg * std::acos(-1.0) / 180.0;
    const double cx = std::sin(phi), cz = std::cos(phi);
    for (Vec3& x : c.particles.x) {
        const double s = (x.x - kSize / 2) * cx + (x.z - kSize / 2) * cz;  // along the bend
        const double t = -(x.x - kSize / 2) * cz + (x.z - kSize / 2) * cx;  // along the axis
        const double a = std::sin(kK * s) / kK, y = (1.0 - std::cos(kK * s)) / kK;
        x = {a * cx - t * cz + kSize / 2, y, a * cz + t * cx + kSize / 2};
    }
    return energy_ratio(c);
}

}  // namespace

TEST_CASE("staggered mesh: rows have straight sides, mass = density x area, hinges build") {
    const Cloth c = make_staggered_grid({.triangles_x = 10, .width = 0.5, .depth = 0.3,
                                         .areal_density = 0.2});
    double total = 0.0;
    for (double w : c.particles.w) total += 1.0 / w;
    CHECK(total == doctest::Approx(0.2 * 0.5 * 0.3).epsilon(1e-12));
    for (std::size_t k = 0; k < c.nz; ++k) {
        CHECK(c.particles.x[c.vertex(0, k)].x == 0.0);
        CHECK(c.particles.x[c.vertex(c.row_size(k) - 1, k)].x == doctest::Approx(0.5));
    }
    Cloth copy = c;
    CHECK_NOTHROW(build_hinges(copy));  // throws if triangles are inconsistently oriented
}

TEST_CASE("direction: on a staggered (near-equilateral) mesh, bending is the same in every direction") {
    for (double deg : {0.0, 22.5, 45.0, 67.5, 90.0, 135.0}) {
        CAPTURE(deg);
        const double r = direction_ratio(make_staggered_grid({.triangles_x = 128, .width = kSize,
                                                              .depth = kSize}), deg);
        CHECK(r == doctest::Approx(1.0).epsilon(0.01).scale(0));
    }
}

TEST_CASE("direction: a square grid (known-bad) is up to 3x stiffer bent across its diagonals") {
    const auto square = [] { return make_grid({.quads_x = 128, .quads_z = 128, .width = kSize,
                                               .depth = kSize}); };
    CHECK(direction_ratio(square(), 0.0) == doctest::Approx(1.0).epsilon(0.015).scale(0));
    CHECK(direction_ratio(square(), 45.0) > 2.5);
}
