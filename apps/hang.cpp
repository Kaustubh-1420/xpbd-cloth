// Demo: a 1 m x 1 m cloth (staggered mesh, stretch + bending) starts flat, pinned at two
// corners, and falls under gravity while one pin slides in towards the other, gathering the
// cloth into folds. Writes one OBJ per frame to out/hang/.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>

#include "xpbd/cloth.hpp"
#include "xpbd/io.hpp"

int main() {
    using namespace xpbd;

    Cloth cloth = make_staggered_grid({.triangles_x = 30, .stretch_compliance = 1e-5});
    const std::size_t fixed = cloth.vertex(0, 0);
    const std::size_t moving = cloth.vertex(cloth.row_size(0) - 1, 0);
    pin(cloth.particles, fixed);
    pin(cloth.particles, moving);
    const double x_start = cloth.particles.x[moving].x;
    constexpr double x_end = 0.45, slide_time = 2.0;  // m, s
    build_hinges(cloth);
    set_bending_normalised(cloth, 5e-5);  // N m

    constexpr double fps = 30.0;
    constexpr double duration = 5.0;  // s
    constexpr int substeps = 80;
    // Light velocity damping (air-like, 1/s) so the cloth settles instead of swinging over the
    // pins; there is no self-collision in this solver, so a wild swing would pass through itself.
    const StepParams s{.dt = 1.0 / fps / substeps, .iterations = 5, .damping = 1.5};

    const std::filesystem::path dir = "out/hang";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);

    const int frames = static_cast<int>(fps * duration);
    for (int f = 0; f <= frames; ++f) {
        write_obj(dir / std::format("frame_{:04}.obj", f), cloth.particles.x, cloth.triangles);
        for (int n = 0; n < substeps; ++n) {
            // Kinematic pin: an infinite-mass particle moves only where we put it.
            const double t = (f * substeps + n) * s.dt;
            const double u = std::min(1.0, t / slide_time);
            cloth.particles.x[moving].x = x_start + (x_end - x_start) * u;
            step(cloth.particles, cloth.stretch, cloth.bending, s);
        }
    }

    double max_strain = 0.0;
    for (const auto& c : cloth.stretch) {
        const double len = length(cloth.particles.x[c.i] - cloth.particles.x[c.j]);
        max_strain = std::max(max_strain, std::abs(len - c.rest_length) / c.rest_length);
    }
    std::printf("wrote %d frames to %s; max edge strain at end %.2f%%\n", frames + 1, dir.c_str(),
                100.0 * max_strain);
}
