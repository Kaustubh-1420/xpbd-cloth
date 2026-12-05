// Energy drift: the hanging cloth (two corners pinned, no floor) at several time steps.
// Writes out/energy.csv: substeps, t, kinetic, gravity, elastic, total.

#include <cstdio>
#include <filesystem>
#include <fstream>

#include "xpbd/cloth.hpp"
#include "xpbd/energy.hpp"

int main() {
    using namespace xpbd;

    constexpr double fps = 60.0;
    constexpr double duration = 10.0;           // s
    constexpr double compliance = 1e-3;         // m/N per edge: soft enough to converge
    constexpr int substep_counts[] = {5, 10, 20, 40};

    std::filesystem::create_directories("out");
    std::ofstream csv("out/energy.csv");
    csv << "substeps,t,kinetic,gravity,elastic,total\n";

    for (int substeps : substep_counts) {
        Cloth cloth = make_grid({.quads_x = 20, .quads_z = 20, .stretch_compliance = compliance});
        pin(cloth.particles, cloth.vertex(0, 0));
        pin(cloth.particles, cloth.vertex(cloth.nx - 1, 0));
        const StepParams s{.dt = 1.0 / fps / substeps, .iterations = 1};

        const int frames = static_cast<int>(fps * duration);
        double e0 = 0.0, e_end = 0.0;
        for (int f = 0; f <= frames; ++f) {
            const Energy e = compute_energy(cloth.particles, cloth.stretch, s.gravity);
            if (f == 0) e0 = e.total();
            e_end = e.total();
            csv << substeps << ',' << f / fps << ',' << e.kinetic << ',' << e.gravity << ','
                << e.elastic << ',' << e.total() << '\n';
            for (int n = 0; n < substeps; ++n) step(cloth.particles, cloth.stretch, s);
        }
        std::printf("substeps %2d (dt = 1/%4.0f s): energy change over %.0f s = %+.4f J\n",
                    substeps, fps * substeps, duration, e_end - e0);
    }
}
