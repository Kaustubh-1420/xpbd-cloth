"""Plot out/energy.csv and out/energy_summary.csv (made by xpbd_energy) to out/energy.png.

Usage: .venv/bin/python scripts/plot_energy.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TEXT, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
RAMP = ["#84b9f3", "#519ced", "#1757ac", "#0e3d7e"]  # ordinal: coarse -> fine time step
EARLY, LATE = "#257de0", "#f47230"

d = np.genfromtxt("out/energy.csv", delimiter=",", names=True)
s = np.genfromtxt("out/energy_summary.csv", delimiter=",", names=True)
finest_strain = s["peak_strain"][np.argmax(s["substeps"])]
converged = s["peak_strain"] < 1.5 * finest_strain  # strain near the physical value

fig, (a, b) = plt.subplots(1, 2, figsize=(13, 4.6))

# A. Total energy change over time at four converged time steps.
for sub, color in zip((80, 160, 320, 1280), RAMP):
    r = d[d["substeps"] == sub]
    a.plot(r["t"], r["total"] - r["total"][0], color=color, lw=1.8,
           label=f"{sub} substeps (dt = 1/{60 * sub} s)")
a.axhline(0, color=MUTED, lw=0.8)
a.set_xlabel("time [s]", color=TEXT)
a.set_ylabel("total energy change [J]", color=TEXT)
a.set_title("A. Hanging cloth, no damping: energy lost over time", color=TEXT, fontsize=10,
            loc="left")
a.legend(frameon=False, fontsize=8, loc="lower left")

# B. Energy lost vs time step, early (0.5 s) and late (10 s).
subs = s["substeps"]
for t, color, label in ((0.5, EARLY, "after 0.5 s"), (10.0, LATE, "after 10 s")):
    lost = []
    for sub in s["substeps"]:
        r = d[d["substeps"] == sub]
        k = np.argmin(np.abs(r["t"] - t))
        lost.append(-(r["total"][k] - r["total"][0]))
    lost = np.array(lost)
    ok = converged & (lost > 0)
    b.plot(subs[ok], lost[ok], "-", color=color, lw=2)
    b.scatter(subs[ok], lost[ok], s=40, color=color, zorder=3)
    b.text(subs[ok][-1] * 1.12, lost[ok][-1], label, color=TEXT, fontsize=8, va="center")
b.set_xscale("log", base=2)
b.set_yscale("log")
ticks = [int(n) for n in subs[converged]]
b.set_xticks(ticks, [str(n) for n in ticks])
b.minorticks_off()
b.set_xlim(ticks[0] / 1.3, ticks[-1] * 3.0)
b.set_xlabel("substeps per 1/60 s frame (dt = 1/(60 n) s)", color=TEXT)
b.set_ylabel("energy lost [J]", color=TEXT)
b.set_title("B. Early loss shrinks with dt; late loss converges slowly", color=TEXT, fontsize=10,
            loc="left")
n_bad = int((~converged).sum())
b.text(0.02, 0.70, f"{n_bad} coarsest time steps omitted: solver not converged\n"
       f"(peak edge strain > 1.5x the finest run's)", transform=b.transAxes, color=MUTED,
       fontsize=8, va="top")

for ax in (a, b):
    ax.grid(True, color=GRID, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(MUTED)
    ax.tick_params(colors=MUTED)

fig.text(0.01, 0.01, "1 m x 1 m cloth, staggered mesh (20 across), two corners pinned, stretch "
         "compliance 1e-3 m/N per edge, bending D = 1e-5 N m, 1 iteration per substep. "
         "No physical damping: every joule lost is numerical dissipation.",
         color=MUTED, fontsize=7)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig("out/energy.png", dpi=130)
print("wrote out/energy.png")
