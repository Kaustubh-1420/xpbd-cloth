// Data for the solver-cost figure: how much XPBD work a static answer needs.
//
// Cantilevered strip on the staggered mesh, normalised bending. XPBD is run to rest at a
// fixed time step with N iterations per step, and its tip sag compared with the
// small-deflection static solution of the same discrete model (the reference).
// Writes out/solver_cost.csv: mesh, resolution, grading, iterations, xpbd, reference, steps.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <vector>

#include "xpbd/scenes.hpp"
#include "xpbd/static.hpp"

namespace {

using namespace xpbd;

constexpr double kD = 4.9e-3;  // N m
constexpr double kG = 9.81;    // m/s^2
constexpr double kDt = 1.0 / 2000.0;

struct Case {
    int resolution;
    double grading;
};

}  // namespace

int main() {
    std::filesystem::create_directories("out");
    std::ofstream csv("out/solver_cost.csv");
    csv << "resolution,grading,iterations,xpbd,reference,steps\n";

    const Case cases[] = {{4, 1.0}, {8, 1.0}, {16, 1.0}, {8, 1.5}};
    for (const Case& k : cases) {
        std::vector<int> iteration_counts{3, 10, 30, 100, 300, 1000};
        if (k.resolution == 16) iteration_counts.push_back(3000);  // still 5.8% off at 1000
        const CantileverSpec spec{.mesh = MeshKind::Staggered, .resolution = k.resolution,
                                  .grading = k.grading};
        Cloth ref_cloth = make_cantilever(spec);
        set_bending_normalised(ref_cloth, kD);
        const double reference = -tip_mean(ref_cloth, solve_static_sag(ref_cloth, -kG).sag);

        for (int iterations : iteration_counts) {
            Cloth c = make_cantilever(spec);
            set_bending_normalised(c, kD);
            const StepParams s{.dt = kDt, .iterations = iterations,
                               .gravity = {0.0, -kG, 0.0}, .damping = 20.0};
            int steps = 0;
            for (; steps < static_cast<int>(10.0 / kDt); ++steps) {  // at most 10 s
                step(c.particles, c.stretch, c.bending, s);
                double vmax = 0.0;
                for (const Vec3& v : c.particles.v) vmax = std::max(vmax, length(v));
                if (vmax < 1e-8) break;
            }
            const double sag = tip_sag(c);
            csv << k.resolution << ',' << k.grading << ',' << iterations << ',' << sag << ','
                << reference << ',' << steps << '\n';
            csv.flush();
            std::printf("%2d across, grading %.1f, %4d it: XPBD %8.3f mm  ref %.3f mm  (%+.1f%%)\n",
                        k.resolution, k.grading, iterations, 1e3 * sag, 1e3 * reference,
                        100.0 * (sag - reference) / reference);
            std::fflush(stdout);
        }
    }
}
