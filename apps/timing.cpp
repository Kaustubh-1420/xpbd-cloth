// Timing: wall-clock cost of one XPBD step on a swinging cloth (staggered mesh, stretch +
// bending, two corners pinned), across mesh sizes and iteration counts. Single thread.
//
// For each case: warm up, then time 5 batches of steps (each at least 0.5 s) and take the
// median. Writes out/timing.csv.

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <vector>

#include "xpbd/cloth.hpp"

namespace {

using namespace xpbd;
using Clock = std::chrono::steady_clock;

Cloth swinging_cloth(int triangles_x) {
    Cloth c = make_staggered_grid({.triangles_x = triangles_x, .stretch_compliance = 1e-5});
    pin(c.particles, c.vertex(0, 0));
    pin(c.particles, c.vertex(c.row_size(0) - 1, 0));
    build_hinges(c);
    set_bending_normalised(c, 5e-5);
    return c;
}

}  // namespace

int main() {
    std::filesystem::create_directories("out");
    std::ofstream csv("out/timing.csv");
    csv << "triangles_x,vertices,stretch,hinges,iterations,ms_per_step,ns_per_projection\n";

    for (int tx : {10, 20, 40, 80, 160}) {
        for (int iterations : {1, 5, 20}) {
            Cloth c = swinging_cloth(tx);
            const StepParams s{.dt = 1.0 / 60.0 / 40.0, .iterations = iterations};
            for (int n = 0; n < 50; ++n) step(c.particles, c.stretch, c.bending, s);  // warm-up

            std::vector<double> per_step;  // seconds
            for (int batch = 0; batch < 5; ++batch) {
                int steps = 0;
                const auto t0 = Clock::now();
                double elapsed = 0.0;
                while (elapsed < 0.5) {
                    for (int n = 0; n < 10; ++n) step(c.particles, c.stretch, c.bending, s);
                    steps += 10;
                    elapsed = std::chrono::duration<double>(Clock::now() - t0).count();
                }
                per_step.push_back(elapsed / steps);
            }
            std::sort(per_step.begin(), per_step.end());
            const double t = per_step[per_step.size() / 2];
            const double projections =
                static_cast<double>(iterations) *
                static_cast<double>(c.stretch.size() + c.bending.size());

            csv << tx << ',' << c.particles.size() << ',' << c.stretch.size() << ','
                << c.bending.size() << ',' << iterations << ',' << 1e3 * t << ','
                << 1e9 * t / projections << '\n';
            std::printf("%3d across (%6zu vertices), %2d it: %8.3f ms/step, %5.1f ns/projection\n",
                        tx, c.particles.size(), iterations, 1e3 * t, 1e9 * t / projections);
            std::fflush(stdout);
        }
    }
}
