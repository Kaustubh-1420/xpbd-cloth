// Data for the bending figure. Three experiments, each written to its own CSV in out/:
//
//   bend_energy.csv     cloth rolled onto a cylinder (no solver): stored bending energy over
//                       plate theory, as the mesh is refined, uniform and graded rows,
//                       naive and normalised bending. Staggered (near-equilateral) mesh.
//   bend_grading.csv    cantilevered strip, small-deflection static solution: tip sag over
//                       Euler-Bernoulli as the rows are graded, naive and normalised, at
//                       three resolutions. Plus one converged XPBD run as a check.
//   bend_direction.csv  cloth rolled onto a cylinder in different directions: energy over
//                       plate theory, square grid vs staggered mesh.
//
// Naive bending uses one compliance for every hinge: the mean of the normalised
// compliances on the uniform mesh of the same kind and resolution, so the two agree there.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string_view>

#include "xpbd/energy.hpp"
#include "xpbd/scenes.hpp"
#include "xpbd/static.hpp"

namespace {

using namespace xpbd;

constexpr double kD = 4.9e-3;  // N m
constexpr double kG = 9.81;    // m/s^2

double mean_normalised_compliance(Cloth c) {
    set_bending_normalised(c, kD);
    double sum = 0.0;
    for (const auto& b : c.bending) sum += b.compliance;
    return sum / static_cast<double>(c.bending.size());
}

Cloth staggered_square(int q, double grading, double size) {
    const double h = size / q;
    const int n = std::max(1, static_cast<int>(std::lround(size / (h * std::sqrt(3.0) / 2.0))));
    std::vector<double> rows;
    for (int k = 0; k <= n; ++k) rows.push_back(size * std::pow(double(k) / n, grading));
    Cloth c = make_staggered_grid({.triangles_x = q, .width = size, .z_rows = rows});
    build_hinges(c);
    return c;
}

double energy_ratio(const Cloth& c, double kappa, double size) {
    return bending_energy(c.particles, c.bending) / (0.5 * kD * kappa * kappa * size * size);
}

void energy_vs_refinement() {
    constexpr double size = 0.1, kappa = 2.0;
    std::ofstream csv("out/bend_energy.csv");
    csv << "resolution,grading,weighting,ratio\n";
    for (int q : {8, 16, 32, 64, 128}) {
        const double naive = mean_normalised_compliance(staggered_square(q, 1.0, size));
        for (double grading : {1.0, 2.0}) {
            for (const char* weighting : {"naive", "normalised"}) {
                Cloth c = staggered_square(q, grading, size);
                if (std::string_view(weighting) == "naive")
                    set_bending_naive(c, naive);
                else
                    set_bending_normalised(c, kD);
                roll_onto_cylinder(c, kappa, 0.0, size / 2, size / 2);
                csv << q << ',' << grading << ',' << weighting << ','
                    << energy_ratio(c, kappa, size) << '\n';
            }
        }
    }
    std::printf("wrote out/bend_energy.csv\n");
}

void sag_vs_grading() {
    std::ofstream csv("out/bend_grading.csv");
    csv << "method,resolution,grading,weighting,sag_over_eb\n";
    for (int n : {8, 16, 32}) {
        const CantileverSpec uniform{.mesh = MeshKind::Staggered, .resolution = n};
        const double eb = euler_bernoulli_tip(uniform, kD, kG);
        const double naive = mean_normalised_compliance(make_cantilever(uniform));
        for (int step = 0; step <= 8; ++step) {
            CantileverSpec s = uniform;
            s.grading = 1.0 + step / 8.0;
            for (const char* weighting : {"naive", "normalised"}) {
                Cloth c = make_cantilever(s);
                if (std::string_view(weighting) == "naive")
                    set_bending_naive(c, naive);
                else
                    set_bending_normalised(c, kD);
                const double sag = -tip_mean(c, solve_static_sag(c, -kG).sag);
                csv << "static," << n << ',' << s.grading << ',' << weighting << ',' << sag / eb
                    << '\n';
            }
        }
    }

    // XPBD check on the uniform mesh, where it converges (graded meshes: see the solver-cost
    // figure). 200 iterations per step, run to rest.
    const CantileverSpec s{.mesh = MeshKind::Staggered, .resolution = 8};
    Cloth c = make_cantilever(s);
    set_bending_normalised(c, kD);
    const StepParams p{.dt = 1.0 / 2000.0, .iterations = 200, .gravity = {0.0, -kG, 0.0},
                       .damping = 20.0};
    for (int n = 0; n < 20000; ++n) {
        step(c.particles, c.stretch, c.bending, p);
        double vmax = 0.0;
        for (const Vec3& v : c.particles.v) vmax = std::max(vmax, length(v));
        if (vmax < 1e-8) break;
    }
    csv << "xpbd,8,1,normalised," << tip_sag(c) / euler_bernoulli_tip(s, kD, kG) << '\n';
    std::printf("wrote out/bend_grading.csv\n");
}

void energy_vs_direction() {
    constexpr double size = 0.1, kappa = 2.0;
    constexpr int q = 128;
    std::ofstream csv("out/bend_direction.csv");
    csv << "mesh,angle,ratio\n";
    for (int step = 0; step <= 24; ++step) {
        const double angle = 7.5 * step;
        Cloth square = make_grid({.quads_x = q, .quads_z = q, .width = size, .depth = size});
        build_hinges(square);
        set_bending_normalised(square, kD);
        roll_onto_cylinder(square, kappa, angle, size / 2, size / 2);
        Cloth staggered = staggered_square(q, 1.0, size);
        set_bending_normalised(staggered, kD);
        roll_onto_cylinder(staggered, kappa, angle, size / 2, size / 2);
        csv << "square," << angle << ',' << energy_ratio(square, kappa, size) << '\n';
        csv << "staggered," << angle << ',' << energy_ratio(staggered, kappa, size) << '\n';
    }
    std::printf("wrote out/bend_direction.csv\n");
}

}  // namespace

int main() {
    std::filesystem::create_directories("out");
    energy_vs_refinement();
    sag_vs_grading();
    energy_vs_direction();
}
