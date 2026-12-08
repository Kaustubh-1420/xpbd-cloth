"""Plot out/residual.csv (made by xpbd_residual) to out/residual.png.

Usage: .venv/bin/python scripts/plot_residual.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
CASES = {
    (4, 1.0): ("#257de0", "4 across, uniform"),
    (8, 1.0): ("#f47230", "8 across, uniform"),
    (8, 1.5): ("#00b894", "8 across, graded (p = 1.5)"),
}
FLOOR = 0.5  # % : below this the error is geometric nonlinearity, not solver error

d = np.genfromtxt("out/residual.csv", delimiter=",", names=True)
fig, ax = plt.subplots(figsize=(7.5, 5))

ax.axvline(3e-4, color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(2.6e-4, 300, "below ~3×10⁻⁴ rad:\nwithin 1% in these runs", color=MUTED,
        fontsize=8, ha="right")
ax.axhspan(1e-2, FLOOR, color="#f2f2f2", zorder=0)
ax.text(1.2e-7, 0.13, "floor: geometric nonlinearity\n(residual keeps falling, error doesn't)",
        color=MUTED, fontsize=8)

for (n, p), (color, label) in CASES.items():
    r = d[(d["resolution"] == n) & (d["grading"] == p) & (d["settled"] == 1)]
    err = 100 * np.abs(r["error"])
    order = np.argsort(r["bending_rms"])
    ax.plot(r["bending_rms"][order], err[order], "-o", color=color, lw=1.8, ms=7)
    k = np.argmax(r["bending_rms"])
    ax.text(r["bending_rms"][k] * 1.25, err[k], label, color=TEXT, fontsize=8, va="center")
    for it, xr, e in zip(r["iterations"], r["bending_rms"], err):
        ax.annotate(f"{int(it)}", (xr, e), xytext=(4, -10), textcoords="offset points",
                    fontsize=7, color=MUTED)

ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(8e-8, 0.6)
ax.set_ylim(0.1, 2000)
ax.set_xlabel("bending constraint residual of the last step, RMS [rad]", color=TEXT)
ax.set_ylabel("true tip-sag error vs static solution [%]", color=TEXT)
ax.set_title("The residual tracks the true error, with no reference needed",
             color=TEXT, fontsize=10, loc="left")
ax.grid(True, which="major", color=GRID, lw=0.8)
ax.spines[["top", "right"]].set_visible(False)
ax.spines[["left", "bottom"]].set_color(MUTED)
ax.tick_params(colors=MUTED)
fig.text(0.01, 0.01, "Cantilevered strip, staggered mesh, run to rest at dt = 1/2000 s. Small "
         "numbers: iterations per step. Runs that never came to rest are left out.",
         color=MUTED, fontsize=7)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig("out/residual.png", dpi=130)
print("wrote out/residual.png")
