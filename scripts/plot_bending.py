"""Plot the bending figure from out/bend_*.csv (made by xpbd_bending_figure).

Usage: .venv/bin/python scripts/plot_bending.py   ->  out/bending.png
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
NAIVE, NORMALISED, SQUARE = "#f47230", "#257de0", "#6b6b6b"


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf-8")


def tidy(ax, xlabel, ylabel, title):
    ax.set_xlabel(xlabel, color=TEXT)
    ax.set_ylabel(ylabel, color=TEXT)
    ax.set_title(title, color=TEXT, fontsize=10, loc="left")
    ax.grid(True, color=GRID, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED)


def reference(ax, label, x):
    ax.axhline(1.0, color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(x, 1.012, label, color=MUTED, fontsize=8)


fig, (a, b, c) = plt.subplots(1, 3, figsize=(16, 4.8))

# A. Stored energy on a cylinder vs plate theory, as the mesh is refined.
e = load("out/bend_energy.csv")
for weighting, color in (("naive", NAIVE), ("normalised", NORMALISED)):
    for grading, ls, marker in ((1.0, "-", "o"), (2.0, "--", "s")):
        r = e[(e["weighting"] == weighting) & (e["grading"] == grading)]
        a.plot(r["resolution"], r["ratio"], ls, marker=marker, color=color, lw=2, ms=6,
               mfc="white" if grading == 2.0 else color, zorder=3 if grading == 2.0 else 2)
a.set_xscale("log", base=2)
a.set_xticks([8, 16, 32, 64, 128], ["8", "16", "32", "64", "128"])
reference(a, "plate theory", 8)
a.text(140, 1.32, "naive, graded", color=TEXT, fontsize=8, va="center")
a.text(140, 1.005, "naive, uniform", color=TEXT, fontsize=8, va="bottom")
a.text(140, 0.985, "normalised,\nuniform = graded", color=TEXT, fontsize=8, va="top")
a.set_xlim(6.5, 400)
tidy(a, "triangles across (mesh resolution)", "bending energy / plate theory",
     "A. Cloth rolled onto a cylinder (no solver)")

# B. Cantilever sag vs grading, small-deflection static solution, plus one XPBD run.
g = load("out/bend_grading.csv")
st = g[g["method"] == "static"]
for weighting, color in (("naive", NAIVE), ("normalised", NORMALISED)):
    for n, ls in ((8, ":"), (32, "-")):
        r = st[(st["weighting"] == weighting) & (st["resolution"] == n)]
        b.plot(r["grading"], r["sag_over_eb"], ls, color=color, lw=2)
x = g[g["method"] == "xpbd"]
b.scatter(x["grading"], x["sag_over_eb"], s=70, facecolor="white", edgecolor=TEXT, lw=1.5,
          zorder=4)
b.annotate("XPBD run to rest\n(8 across, uniform)", (x["grading"][0], x["sag_over_eb"][0]),
           xytext=(1.12, 1.45), fontsize=8, color=TEXT,
           arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
reference(b, "beam theory (Euler-Bernoulli)", 1.55)
b.text(2.02, 1.98, "naive", color=TEXT, fontsize=8, va="center")
b.text(2.02, 1.10, "normalised", color=TEXT, fontsize=8, va="center")
b.plot([], [], "-", color=MUTED, lw=2, label="32 triangles across")
b.plot([], [], ":", color=MUTED, lw=2, label="8 triangles across")
b.legend(frameon=False, fontsize=8, loc="upper left")
b.set_xlim(0.97, 2.2)
tidy(b, "row grading exponent p   (rows at z = L (k/n)^p; 1 = uniform)", "tip sag / beam theory",
     "B. Cantilevered strip under its own weight")

# C. Energy vs bending direction: square grid vs staggered mesh.
d = load("out/bend_direction.csv")
for mesh, color, label in (("square", SQUARE, "square grid (one diagonal)"),
                           ("staggered", NORMALISED, "staggered (near-equilateral)")):
    r = d[d["mesh"] == mesh]
    c.plot(r["angle"], r["ratio"], "-o", color=color, lw=2, ms=4, label=label)
c.set_xticks([0, 45, 90, 135, 180])
reference(c, "plate theory", 150)
c.text(46, 2.98, "square grid", color=TEXT, fontsize=8, va="bottom")
c.text(6, 1.07, "staggered mesh", color=TEXT, fontsize=8, va="bottom")
tidy(c, "bending direction relative to the mesh [degrees]", "bending energy / plate theory",
     "C. Same bend, different directions (128 across)")

fig.text(0.01, 0.01,
         "Normalised: hinge weight |e|^2/(A1+A2), alpha = 1/(D w); naive: one compliance for every "
         "hinge, equal to normalised on the uniform mesh. Staggered mesh in A and B. B uses the "
         "small-deflection static solution; XPBD agrees to 0.1% where it converges.",
         color=MUTED, fontsize=7)
fig.tight_layout(rect=(0, 0.035, 1, 1))
fig.savefig("out/bending.png", dpi=130)
print("wrote out/bending.png")
