// Stability map: where does XPBD blow up? A 1 m x 1 m cloth (staggered mesh, 20 across,
// stretch + bending), tilted 30 degrees, dropped onto a frictionless floor; 2 s simulated.
// Swept: bending stiffness D, iterations per substep, substeps per 1/60 s frame.
//
// The floor is frictionless and there is no damping, so a stable run can only lose energy.
// A run is unstable if its kinetic + gravitational energy ever rises above the start by more
// than 1% of the energy released by the fall, or a position becomes NaN. (Constraint energy
// is left out: with an unconverged solver, C^2 / 2 alpha counts solver error as stored
// energy. A real blow-up shows up as motion.) Also recorded: the worst hinge
// angle (folding through itself is allowed: there is no self-collision) and the worst edge
// strain (a sign of non-convergence, not of blow-up). Writes out/stability.csv.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#include "xpbd/cloth.hpp"
#include "xpbd/energy.hpp"

namespace {

using namespace xpbd;

struct Outcome {
    double max_angle = 0.0;   // rad
    double max_strain = 0.0;
    double max_gain = 0.0;     // J, largest rise of kinetic + gravity above its start
    bool nan = false;
    double scale = 1.0;        // J, energy released by the fall (m g h)
    bool unstable() const { return nan || max_gain > 0.01 * scale; }
};

Outcome drop(double D, int substeps, int iterations) {
    Cloth c = make_staggered_grid({.triangles_x = 20, .stretch_compliance = 1e-5});
    build_hinges(c);
    set_bending_normalised(c, D);
    const double tilt = 30.0 * std::acos(-1.0) / 180.0;
    for (Vec3& x : c.particles.x) x = {x.x, 0.6 + x.z * std::sin(tilt), x.z * std::cos(tilt)};

    const StepParams s{.dt = 1.0 / 60.0 / substeps, .iterations = iterations,
                       .ground = Ground{.height = 0.0, .offset = 0.005}};
    Outcome o;
    const Energy e0 = compute_energy(c.particles, c.stretch, c.bending, s.gravity);
    double mass = 0.0;
    for (double w : c.particles.w) mass += 1.0 / w;
    o.scale = mass * 9.81 * 0.6;
    for (int frame = 0; frame < 120; ++frame) {
        for (int n = 0; n < substeps; ++n) step(c.particles, c.stretch, c.bending, s);
        for (const auto& b : c.bending) o.max_angle = std::max(o.max_angle, std::abs(b.angle));
        for (const auto& e : c.stretch) {
            const double len = length(c.particles.x[e.i] - c.particles.x[e.j]);
            if (std::isnan(len)) o.nan = true;
            o.max_strain = std::max(o.max_strain, std::abs(len - e.rest_length) / e.rest_length);
        }
        const Energy e = compute_energy(c.particles, c.stretch, c.bending, s.gravity);
        o.max_gain = std::max(o.max_gain, (e.kinetic + e.gravity) - (e0.kinetic + e0.gravity));
        if (o.nan) break;
    }
    return o;
}

}  // namespace

int main() {
    std::filesystem::create_directories("out");
    std::ofstream csv("out/stability.csv");
    csv << "D,substeps,iterations,max_angle,max_strain,max_gain,scale,nan,unstable\n";
    for (int substeps : {20, 80, 320}) {
        for (double D : {1e-6, 1e-5, 1e-4, 1e-3}) {
            for (int iterations : {1, 2, 5, 10}) {
                const Outcome o = drop(D, substeps, iterations);
                csv << D << ',' << substeps << ',' << iterations << ',' << o.max_angle << ','
                    << o.max_strain << ',' << o.max_gain << ',' << o.scale << ',' << o.nan << ','
                    << o.unstable() << '\n';
                std::printf("substeps %3d  D %.0e  it %2d: angle %5.2f rad, strain %5.1f%%, "
                            "energy gain %+.4f J%s\n",
                            substeps, D, iterations, o.max_angle, 100.0 * o.max_strain, o.max_gain,
                            o.unstable() ? "  UNSTABLE" : "");
                std::fflush(stdout);
            }
        }
    }
}
