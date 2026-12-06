"""Plot the cantilever experiments to out/bending_refinement.png.

Reads out/cantilever_convergence.csv and out/cantilever_normalisation.csv (from
xpbd_cantilever). A normalisation point counts as converged when the two smallest time
steps agree within 5% AND the sag is below half the strip length (two runs that both
collapse to hanging straight down agree with each other, but neither is converged).

Usage: .venv/bin/python scripts/plot_cantilever.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

L_MM, RHO, G, D = 100.0, 0.2, 9.81, 4.9e-3
EB_MM = 1e3 * RHO * G * 0.1**4 / (8 * D)

TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
RAMP = ["#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e"]  # ordinal: rough -> fine
NAIVE, NORMALISED = "#f47230", "#257de0"


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")


def style(ax):
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks([4, 8, 16, 32], ["4", "8", "16", "32"])
    ax.set_xlim(3.4, 48)
    ax.set_xlabel("quads along the strip (mesh resolution)", color=TEXT)
    ax.set_ylabel("tip sag [mm], log scale", color=TEXT)
    ax.grid(True, which="major", color=GRID, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED)
    ax.axhline(EB_MM, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(3.6, EB_MM * 1.08, f"beam theory {EB_MM:.1f} mm", color=MUTED, fontsize=8)


conv = load("out/cantilever_convergence.csv")
norm = load("out/cantilever_normalisation.csv")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

# Panel A: one material, one bending model; only the solver budget changes.
budgets = list(dict.fromkeys(conv["budget"]))
for budget, color in zip(budgets, RAMP):
    r = conv[conv["budget"] == budget]
    ax1.plot(r["qz"], 1e3 * r["tip"], "-o", color=color, lw=2, ms=6, label=budget)
for budget, color, dy in ((budgets[0], RAMP[0], 1.0), (budgets[-1], RAMP[-1], 0.85)):
    r = conv[conv["budget"] == budget]
    ax1.text(34, 1e3 * r["tip"][-1] * dy, budget, color=TEXT, fontsize=8, va="center")
style(ax1)
ax1.set_title("A. Same strip, same material: a finer mesh needs more solver work",
              color=TEXT, fontsize=10, loc="left")
ax1.legend(title="solver budget", frameon=False, fontsize=8, title_fontsize=8, loc="upper left")

# Panel B: naive vs normalised bending, uniform vs graded mesh, smallest dt.
dts = list(dict.fromkeys(norm["budget"]))
coarse, fine = dts[0], dts[-1]
for mesh, ls in (("uniform", "-"), ("graded", "--")):
    for weighting, color in (("naive", NAIVE), ("normalised", NORMALISED)):
        sel = (norm["mesh"] == mesh) & (norm["weighting"] == weighting)
        a = norm[sel & (norm["budget"] == coarse)]
        b = norm[sel & (norm["budget"] == fine)]
        tip = 1e3 * b["tip"]
        ok = (np.abs(a["tip"] - b["tip"]) / b["tip"] < 0.05) & (tip < 0.5 * L_MM)
        ax2.plot(b["qz"], tip, ls, color=color, lw=2, zorder=2)
        ax2.scatter(b["qz"][ok], tip[ok], s=48, color=color, edgecolor="white", lw=1.5, zorder=3)
        ax2.scatter(b["qz"][~ok], tip[~ok], s=48, facecolor="white", edgecolor=color, lw=1.5,
                    zorder=3)
        # Direct label left of the coarsest point (every series is converged there),
        # spaced by hand because three of the four start within 25% of each other.
        y = {"graded naive": 5.66, "uniform naive": 3.55,
             "uniform normalised": 2.95, "graded normalised": 2.45}[f"{mesh} {weighting}"]
        ax2.text(3.75, y, f"{mesh}, {weighting}", color=TEXT, fontsize=8,
                 va="center", ha="right")
style(ax2)
ax2.set_xlim(1.6, 40)
ax2.texts[-1].set_position((22, EB_MM * 1.08))  # beam-theory label to the right in B
ax2.set_title("B. Naive vs normalised bending, uniform vs graded mesh (dt 1/16000)",
              color=TEXT, fontsize=10, loc="left")
handles = [
    Line2D([], [], color=NAIVE, lw=2, label="naive (same stiffness per hinge)"),
    Line2D([], [], color=NORMALISED, lw=2, label="normalised (discrete shells)"),
    Line2D([], [], color=MUTED, lw=2, ls="-", label="uniform mesh"),
    Line2D([], [], color=MUTED, lw=2, ls="--", label="graded mesh (fine near clamp)"),
    Line2D([], [], color=MUTED, marker="o", ls="", ms=7, label="converged"),
    Line2D([], [], color=MUTED, marker="o", ls="", ms=7, mfc="white", label="not converged"),
]
ax2.legend(handles=handles, frameon=False, fontsize=8, loc="upper left",
           bbox_to_anchor=(0.0, 0.93))

fig.text(0.01, 0.01,
         "Cantilevered strip, L = 100 mm, W = 50 mm, rho = 0.2 kg/m^2, D = 4.9e-3 N m, "
         "XPBD, 10 iterations per step. Converged: dt 1/8000 and 1/16000 agree within 5% "
         "and sag < L/2.", color=MUTED, fontsize=7)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig("out/bending_refinement.png", dpi=130)
print("wrote out/bending_refinement.png")
