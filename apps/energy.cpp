// Energy over time: a 1 m x 1 m cloth (staggered mesh, stretch + bending) starts flat,
// pinned at two corners, and swings under gravity with no damping and no floor. Run at
// several time steps, one iteration per substep.
//
// Writes out/energy.csv (substeps, t, kinetic, gravity, elastic, bending, total) and
// out/energy_summary.csv (substeps, dt, energy change after 10 s, peak edge strain).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>

#include "xpbd/cloth.hpp"
#include "xpbd/energy.hpp"

int main() {
    using namespace xpbd;

    constexpr double fps = 60.0;
    constexpr double duration = 10.0;     // s
    constexpr double compliance = 1e-3;   // m/N per edge: soft enough to converge
    constexpr double D = 1e-5;            // N m, bending stiffness
    constexpr int substep_counts[] = {5, 10, 20, 40, 80, 160, 320, 1280};

    std::filesystem::create_directories("out");
    std::ofstream csv("out/energy.csv"), summary("out/energy_summary.csv");
    csv << "substeps,t,kinetic,gravity,elastic,bending,total\n";
    summary << "substeps,dt,energy_change,peak_strain\n";

    for (int substeps : substep_counts) {
        Cloth cloth = make_staggered_grid({.triangles_x = 20, .stretch_compliance = compliance});
        pin(cloth.particles, cloth.vertex(0, 0));
        pin(cloth.particles, cloth.vertex(cloth.row_size(0) - 1, 0));
        build_hinges(cloth);
        set_bending_normalised(cloth, D);
        const StepParams s{.dt = 1.0 / fps / substeps, .iterations = 1};

        const int frames = static_cast<int>(fps * duration);
        double e0 = 0.0, e_end = 0.0, peak_strain = 0.0;
        for (int f = 0; f <= frames; ++f) {
            const Energy e = compute_energy(cloth.particles, cloth.stretch, cloth.bending,
                                            s.gravity);
            if (f == 0) e0 = e.total();
            e_end = e.total();
            csv << substeps << ',' << f / fps << ',' << e.kinetic << ',' << e.gravity << ','
                << e.elastic << ',' << e.bending << ',' << e.total() << '\n';
            for (const auto& c : cloth.stretch) {
                const double len = length(cloth.particles.x[c.i] - cloth.particles.x[c.j]);
                peak_strain = std::max(peak_strain, std::abs(len - c.rest_length) / c.rest_length);
            }
            for (int n = 0; n < substeps; ++n) step(cloth.particles, cloth.stretch, cloth.bending, s);
        }
        summary << substeps << ',' << s.dt << ',' << e_end - e0 << ',' << peak_strain << '\n';
        std::printf("substeps %3d (dt = 1/%5.0f s): energy change %+.4f J, peak strain %.1f%%\n",
                    substeps, fps * substeps, e_end - e0, 100.0 * peak_strain);
    }
}
