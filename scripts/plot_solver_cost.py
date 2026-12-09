"""Plot out/solver_cost.csv (made by xpbd_solver_cost) to out/solver_cost.png.

Usage: .venv/bin/python scripts/plot_solver_cost.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
# Uniform meshes are ordered by resolution: one hue, light -> dark. Graded is its own entity.
STYLE = {
    (4, 1.0): ("#84b9f3", "4 across, uniform"),
    (8, 1.0): ("#257de0", "8 across, uniform"),
    (16, 1.0): ("#0e3d7e", "16 across, uniform"),
    (8, 1.5): ("#f47230", "8 across, graded (p = 1.5)"),
}

d = np.genfromtxt("out/solver_cost.csv", delimiter=",", names=True)
fig, ax = plt.subplots(figsize=(7.5, 4.8))
for (n, p), (color, label) in STYLE.items():
    r = d[(d["resolution"] == n) & (d["grading"] == p)]
    err = 100 * np.abs(r["xpbd"] - r["reference"]) / r["reference"]
    settled = r["steps"] < 20000  # runs that hit the 10 s cap never came to rest
    ax.plot(r["iterations"], err, "-", color=color, lw=2)
    ax.scatter(r["iterations"][settled], err[settled], s=40, color=color, zorder=3)
    ax.scatter(r["iterations"][~settled], err[~settled], s=40, facecolor="white",
               edgecolor=color, lw=1.5, zorder=3)
    ax.text(r["iterations"][-1] * 1.15, err[-1], label, color=TEXT, fontsize=8, va="center")

ax.axhline(1.0, color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(3.1, 1.12, "1% error", color=MUTED, fontsize=8)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(2.5, 8000)
ax.set_xlabel("XPBD iterations per time step (dt = 1/2000 s, run to rest)", color=TEXT)
ax.set_ylabel("tip sag error vs static solution [%]", color=TEXT)
ax.set_title("Same model, same material: finer or graded meshes need far more solver work",
             color=TEXT, fontsize=10, loc="left")
ax.grid(True, which="major", color=GRID, lw=0.8)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["left", "bottom"]].set_color(MUTED)
ax.tick_params(colors=MUTED)
ax.scatter([], [], s=40, color=MUTED, label="came to rest")
ax.scatter([], [], s=40, facecolor="white", edgecolor=MUTED, lw=1.5,
           label="never came to rest (10 s cap)")
ax.legend(frameon=False, fontsize=8, loc="upper right")
fig.text(0.01, 0.01, "Cantilevered strip, staggered mesh, normalised bending. Reference: "
         "small-deflection static solution of the same discrete model.\nThe ~0.4% floor of "
         "converged runs is most likely geometric nonlinearity (XPBD is nonlinear, the reference linear).\n"
         "16 across at 3000 sits below it by coincidence: 0.35% leftover under-convergence cancels it.",
         color=MUTED, fontsize=7)
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig("out/solver_cost.png", dpi=130)
print("wrote out/solver_cost.png")
