#pragma once
#include <cstddef>
#include <vector>

#include "xpbd/vec3.hpp"

namespace xpbd {

// Particle state as "structure of arrays": one array per field rather than one array of
// particle structs. Loops that touch only positions then read only positions.
struct Particles {
    std::vector<Vec3> x;       // positions [m]
    std::vector<Vec3> v;       // velocities [m/s]
    std::vector<double> w;     // inverse masses [1/kg]; 0 means pinned (infinite mass)
    std::vector<Vec3> x_prev;  // positions at the start of the current step (scratch)

    std::size_t add(Vec3 pos, double inv_mass) {
        x.push_back(pos);
        v.push_back({});
        w.push_back(inv_mass);
        x_prev.push_back(pos);
        return x.size() - 1;
    }
    std::size_t size() const { return x.size(); }
};

}  // namespace xpbd
