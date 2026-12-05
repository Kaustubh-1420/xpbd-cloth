// Demo: a 1 m x 1 m cloth starts flat, pinned at two corners, and falls under gravity.
// Writes one OBJ per frame to out/hang/.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>

#include "xpbd/cloth.hpp"
#include "xpbd/io.hpp"

int main() {
    using namespace xpbd;

    Cloth cloth = make_grid({.quads_x = 20, .quads_z = 20});
    pin(cloth.particles, cloth.vertex(0, 0));
    pin(cloth.particles, cloth.vertex(cloth.nx - 1, 0));

    constexpr double fps = 60.0;
    constexpr double duration = 4.0;  // s
    constexpr int substeps = 20;      // Macklin et al. 2019: many small steps, 1 iteration
    const StepParams s{.dt = 1.0 / fps / substeps, .iterations = 1};

    const std::filesystem::path dir = "out/hang";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);

    const int frames = static_cast<int>(fps * duration);
    for (int f = 0; f <= frames; ++f) {
        write_obj(dir / std::format("frame_{:04}.obj", f), cloth.particles.x, cloth.triangles);
        for (int n = 0; n < substeps; ++n) step(cloth.particles, cloth.stretch, s);
    }

    // How inextensible did it stay? Largest edge strain (relative length change).
    double max_strain = 0.0;
    for (const auto& c : cloth.stretch) {
        const double len = length(cloth.particles.x[c.i] - cloth.particles.x[c.j]);
        max_strain = std::max(max_strain, std::abs(len - c.rest_length) / c.rest_length);
    }
    std::printf("wrote %d frames to %s\n", frames + 1, dir.c_str());
    std::printf("max edge strain at end: %.3f%%\n", 100.0 * max_strain);
}
