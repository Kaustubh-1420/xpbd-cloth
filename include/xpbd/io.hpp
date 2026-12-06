#pragma once
#include <filesystem>
#include <fstream>
#include <span>
#include <stdexcept>

#include "xpbd/cloth.hpp"

namespace xpbd {

// Wavefront OBJ: one "v x y z" line per vertex, one "f a b c" line per triangle.
// OBJ indices start at 1.
inline void write_obj(const std::filesystem::path& path, std::span<const Vec3> x,
                      std::span<const Triangle> tris) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path.string());
    f.precision(9);
    for (const Vec3& v : x) f << "v " << v.x << ' ' << v.y << ' ' << v.z << '\n';
    for (const Triangle& t : tris) f << "f " << t[0] + 1 << ' ' << t[1] + 1 << ' ' << t[2] + 1 << '\n';
}

}  // namespace xpbd
