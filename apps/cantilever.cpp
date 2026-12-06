// Bending under mesh refinement: a cantilevered strip sagging under its own weight.
//
// Strip: free length L along z, width W along x, clamped by two pinned vertex rows (z <= 0)
// so the clamp also fixes the slope. Run to rest, measure the mean sag of the tip row.
// Euler-Bernoulli small-deflection answer for a uniformly loaded cantilever strip:
//     tip = rho g L^4 / (8 D)
//
// Two experiments, written to out/cantilever.csv:
//   convergence:   normalised bending, uniform meshes, several solver budgets (dt, iterations)
//   normalisation: converged budget, naive vs normalised, uniform vs graded meshes

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "xpbd/cloth.hpp"

namespace {

using namespace xpbd;

constexpr double kL = 0.10;    // m, free length
constexpr double kW = 0.05;    // m, width
constexpr double kRho = 0.2;   // kg/m^2
constexpr double kG = 9.81;    // m/s^2
constexpr double kD = 4.9e-3;  // N m, bending stiffness (a stiff, paper-like strip)
constexpr double kGradedPower = 2.0;  // graded rows: z = L (k/n)^p, fine near the clamp

enum class Weighting { Naive, Normalised };

struct Budget {
    const char* name;
    double dt;
    int iterations;
};

struct Run {
    double tip = 0.0;
    int steps = 0;
    bool settled = false;
};

// Row positions: two clamp rows (z = -first spacing, 0), then qz free quads up to z = L.
std::vector<double> row_positions(int qz, bool graded) {
    const double p = graded ? kGradedPower : 1.0;
    std::vector<double> free_rows;
    for (int k = 0; k <= qz; ++k) free_rows.push_back(kL * std::pow(double(k) / qz, p));
    std::vector<double> rows{-free_rows[1]};
    rows.insert(rows.end(), free_rows.begin(), free_rows.end());
    return rows;
}

Run cantilever(int qx, int qz, bool graded, Weighting weighting, double naive_compliance,
               const Budget& b) {
    Cloth c = make_grid({.quads_x = qx, .quads_z = qz + 1, .width = kW,
                         .areal_density = kRho, .z_rows = row_positions(qz, graded)});
    for (std::size_t i = 0; i < c.nx; ++i) {
        pin(c.particles, c.vertex(i, 0));
        pin(c.particles, c.vertex(i, 1));
    }
    build_hinges(c);
    if (weighting == Weighting::Naive)
        set_bending_naive(c, naive_compliance);
    else
        set_bending_normalised(c, kD);

    const StepParams s{.dt = b.dt, .iterations = b.iterations, .gravity = {0.0, -kG, 0.0},
                       .damping = 20.0};
    const int max_steps = static_cast<int>(3.0 / b.dt);  // 3 s of simulated time
    Run r;
    for (r.steps = 1; r.steps <= max_steps; ++r.steps) {
        step(c.particles, c.stretch, c.bending, s);
        double vmax = 0.0;
        for (const Vec3& v : c.particles.v) vmax = std::max(vmax, length(v));
        if (vmax < 1e-6) {
            r.settled = true;
            break;
        }
    }
    for (std::size_t i = 0; i < c.nx; ++i) r.tip -= c.particles.x[c.vertex(i, c.nz - 1)].y;
    r.tip /= static_cast<double>(c.nx);
    return r;
}

}  // namespace

int main(int argc, char** argv) {
    // Which experiment: "convergence", "normalisation" or "all" (default).
    const std::string which = argc > 1 ? argv[1] : "all";
    const bool run_convergence = which == "all" || which == "convergence";
    const bool run_normalisation = which == "all" || which == "normalisation";

    const double eb_tip = kRho * kG * std::pow(kL, 4) / (8.0 * kD);
    std::printf("Euler-Bernoulli tip sag: %.4f mm\n", 1e3 * eb_tip);

    // Naive compliance: tuned so naive == normalised for the hinges that carry this bend
    // (edges along x) on the coarsest uniform mesh. Same move as tuning PBD in the Hooke test.
    const int q0 = 4;
    const double hz0 = kL / q0, hx0 = kW / (q0 / 2);
    const double naive_compliance = 1.0 / (kD * 3.0 * hx0 * hx0 / (hx0 * hz0));

    const int resolutions[] = {4, 8, 16, 32};  // quads along the free length; width gets half
    const Budget budgets[] = {
        {"dt 1/240 x 10 it", 1.0 / 240.0, 10},
        {"dt 1/1200 x 1 it", 1.0 / 1200.0, 1},
        {"dt 1/2000 x 10 it", 1.0 / 2000.0, 10},
        {"dt 1/8000 x 10 it", 1.0 / 8000.0, 10},
        {"dt 1/16000 x 10 it", 1.0 / 16000.0, 10},
    };
    // The normalisation experiment runs at the two smallest dt. Where they disagree, the
    // point is not converged and the plot marks it so.
    const Budget* fine_budgets[] = {&budgets[3], &budgets[4]};

    std::filesystem::create_directories("out");
    std::ofstream conv_csv, norm_csv;
    const char* header = "experiment,mesh,weighting,budget,qz,qx,tip,steps,settled\n";
    if (run_convergence) {
        conv_csv.open("out/cantilever_convergence.csv");
        conv_csv << header;
    }
    if (run_normalisation) {
        norm_csv.open("out/cantilever_normalisation.csv");
        norm_csv << header;
    }

    auto record = [&](std::ofstream& csv, const char* experiment, int qz, bool graded,
                      Weighting w, const Budget& b) {
        const int qx = qz / 2;
        const Run r = cantilever(qx, qz, graded, w, naive_compliance, b);
        const char* mesh = graded ? "graded" : "uniform";
        const char* weighting = w == Weighting::Naive ? "naive" : "normalised";
        csv << experiment << ',' << mesh << ',' << weighting << ',' << b.name << ',' << qz << ','
            << qx << ',' << r.tip << ',' << r.steps << ',' << r.settled << '\n';
        std::printf("%-13s %-7s %-10s %-18s %2dx%-2d tip %8.3f mm  tip/EB %6.3f  %s\n",
                    experiment, mesh, weighting, b.name, qx, qz, 1e3 * r.tip, r.tip / eb_tip,
                    r.settled ? "" : "NOT SETTLED");
        std::fflush(stdout);
    };

    if (run_convergence)
        for (const Budget& b : budgets)
            for (int qz : resolutions)
                record(conv_csv, "convergence", qz, false, Weighting::Normalised, b);

    if (run_normalisation)
        for (const Budget* b : fine_budgets)
            for (bool graded : {false, true})
                for (Weighting w : {Weighting::Naive, Weighting::Normalised})
                    for (int qz : resolutions)
                        record(norm_csv, "normalisation", qz, graded, w, *b);
}
