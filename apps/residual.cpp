// Does the constraint residual predict the true error? Cantilevered strip (staggered mesh,
// normalised bending), run to rest at a fixed time step and several iteration counts. At
// rest, compare the tip-sag error against the static solution (the true error, available
// here) with the constraint residual of the last step (available in any simulation).
// Writes out/residual.csv.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#include "xpbd/residual.hpp"
#include "xpbd/scenes.hpp"
#include "xpbd/static.hpp"

int main() {
    using namespace xpbd;
    constexpr double kD = 4.9e-3, kG = 9.81, kDt = 1.0 / 2000.0;

    std::filesystem::create_directories("out");
    std::ofstream csv("out/residual.csv");
    csv << "resolution,grading,iterations,error,stretch_rms,stretch_max,bending_rms,bending_max,"
           "settled\n";

    struct Case {
        int resolution;
        double grading;
    };
    for (const Case k : {Case{4, 1.0}, Case{8, 1.0}, Case{8, 1.5}}) {
        const CantileverSpec spec{.mesh = MeshKind::Staggered, .resolution = k.resolution,
                                  .grading = k.grading};
        Cloth ref = make_cantilever(spec);
        set_bending_normalised(ref, kD);
        const double reference = -tip_mean(ref, solve_static_sag(ref, -kG).sag);

        for (int iterations : {3, 10, 30, 100, 300}) {
            Cloth c = make_cantilever(spec);
            set_bending_normalised(c, kD);
            const StepParams s{.dt = kDt, .iterations = iterations, .gravity = {0.0, -kG, 0.0},
                               .damping = 20.0};
            bool settled = false;
            for (int n = 0; n < static_cast<int>(10.0 / kDt) && !settled; ++n) {
                step(c.particles, c.stretch, c.bending, s);
                double vmax = 0.0;
                for (const Vec3& v : c.particles.v) vmax = std::max(vmax, length(v));
                settled = vmax < 1e-8;
            }
            const double error = (tip_sag(c) - reference) / reference;
            const Residual r = constraint_residual(c.particles, c.stretch, c.bending, kDt);
            csv << k.resolution << ',' << k.grading << ',' << iterations << ',' << error << ','
                << r.stretch_rms << ',' << r.stretch_max << ',' << r.bending_rms << ','
                << r.bending_max << ',' << settled << '\n';
            csv.flush();
            std::printf("%d across, grading %.1f, %3d it: error %+8.2f%%  residual: stretch %.2e, "
                        "bending %.2e rad%s\n",
                        k.resolution, k.grading, iterations, 100.0 * error, r.stretch_rms,
                        r.bending_rms, settled ? "" : "  (not at rest)");
            std::fflush(stdout);
        }
    }
}
