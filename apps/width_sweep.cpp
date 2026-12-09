// Is the cantilever's gap to beam theory discretisation, or a plate effect? Static solution
// (no solver budget involved) of the staggered cantilever over strip width x edge length.
// The mesh error is first order in edge length h, so each width is extrapolated to h -> 0
// from its two finest meshes: r0 = 2 r(h) - r(2h).
// Writes out/width_sweep.csv (every run) and out/width_sweep_limit.csv (extrapolated).

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <vector>

#include "xpbd/scenes.hpp"
#include "xpbd/static.hpp"

int main() {
    using namespace xpbd;
    constexpr double kD = 4.9e-3, kG = 9.81, kH0 = 0.05;  // edge length = kH0 / divisor

    std::filesystem::create_directories("out");
    std::ofstream csv("out/width_sweep.csv");
    std::ofstream limit("out/width_sweep_limit.csv");
    csv << "width,width_over_length,edge_divisor,resolution,vertices,sag_over_eb,cg_iterations\n";
    limit << "width,width_over_length,sag_over_eb_h0,last_step_change\n";

    for (double width : {0.0125, 0.025, 0.05, 0.1, 0.2, 0.4}) {
        std::vector<double> ratios;
        double length = 0.0;
        for (int divisor : {8, 16, 32, 64}) {
            const int resolution = static_cast<int>(std::lround(width * divisor / kH0));
            const CantileverSpec s{.mesh = MeshKind::Staggered, .resolution = resolution,
                                   .width = width};
            length = s.length;
            Cloth c = make_cantilever(s);
            set_bending_normalised(c, kD);
            const StaticResult r = solve_static_sag(c, -kG);
            const double ratio = -tip_mean(c, r.sag) / euler_bernoulli_tip(s, kD, kG);
            ratios.push_back(ratio);
            csv << width << ',' << width / length << ',' << divisor << ',' << resolution << ','
                << c.particles.size() << ',' << ratio << ',' << r.iterations << '\n';
        }
        const std::size_t n = ratios.size();
        const double extrapolated = 2.0 * ratios[n - 1] - ratios[n - 2];
        limit << width << ',' << width / length << ',' << extrapolated << ','
              << ratios[n - 2] - ratios[n - 1] << '\n';
        std::printf("width/length %5.3f: sag / EB at h -> 0 = %.3f\n", width / length,
                    extrapolated);
    }
}
