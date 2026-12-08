// Demo: a 1 m x 1 m cloth (staggered mesh, stretch + bending), tilted 30 degrees, is dropped
// onto a frictionless floor.
// Writes one OBJ per frame to out/drop/.

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <format>

#include "xpbd/cloth.hpp"
#include "xpbd/io.hpp"

int main() {
    using namespace xpbd;

    Cloth cloth = make_staggered_grid({.triangles_x = 20, .stretch_compliance = 1e-5});
    build_hinges(cloth);
    set_bending_normalised(cloth, 5e-5);  // N m
    const double angle = 30.0 * std::acos(-1.0) / 180.0;
    for (Vec3& x : cloth.particles.x)
        x = {x.x, 0.6 + x.z * std::sin(angle), x.z * std::cos(angle)};

    constexpr double fps = 60.0;
    constexpr double duration = 3.0;
    constexpr int substeps = 80;
    // 5 iterations: at 1 or 2 (with 20 or 80 substeps) the landing blows up through
    // unconverged stretch, whatever the bending stiffness (apps/stability.cpp).
    const StepParams s{.dt = 1.0 / fps / substeps, .iterations = 5,
                       .ground = Ground{.height = 0.0, .offset = 0.005}};

    const std::filesystem::path dir = "out/drop";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);

    const int frames = static_cast<int>(fps * duration);
    for (int f = 0; f <= frames; ++f) {
        write_obj(dir / std::format("frame_{:04}.obj", f), cloth.particles.x, cloth.triangles);
        for (int n = 0; n < substeps; ++n) step(cloth.particles, cloth.stretch, cloth.bending, s);
    }
    std::printf("wrote %d frames to %s\n", frames + 1, dir.c_str());
}
