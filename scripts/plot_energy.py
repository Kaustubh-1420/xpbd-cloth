"""Plot out/energy.csv (from xpbd_energy) to out/energy_drift.png.

Usage: .venv/bin/python scripts/plot_energy.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

d = np.genfromtxt("out/energy.csv", delimiter=",", names=True)
substeps = sorted(set(int(s) for s in d["substeps"]))
colors = ["#b5443b", "#d9a441", "#4f8a5b", "#2c5d8f"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.2))

for s, c in zip(substeps, colors):
    r = d[d["substeps"] == s]
    dt = 1 / (60 * s)
    label = f"{s} substeps (dt = 1/{60 * s} s)"
    style = "--" if s == substeps[0] else "-"
    ax1.plot(r["t"], r["total"] - r["total"][0], style, color=c, lw=1.4, label=label)
ax1.axhline(0, color="#888", lw=0.8)
ax1.set_xlabel("time [s]")
ax1.set_ylabel("total energy change [J]")
ax1.set_title("Energy drift, hanging cloth, 1 iteration per substep")
ax1.legend(frameon=False, fontsize=8)
ax1.annotate("not converged: edge strain >100%,\nelastic term counts solver error",
             xy=(0.5, 7.8), xytext=(2.5, 6), fontsize=8, color=colors[0],
             arrowprops=dict(arrowstyle="->", color=colors[0], lw=0.8))

r = d[d["substeps"] == substeps[-1]]
ax2.plot(r["t"], r["kinetic"], color="#2c5d8f", lw=1.2, label="kinetic")
ax2.plot(r["t"], r["gravity"], color="#4f8a5b", lw=1.2, label="gravitational")
ax2.plot(r["t"], r["elastic"], color="#d9a441", lw=1.2, label="elastic")
ax2.plot(r["t"], r["total"], color="black", lw=1.6, label="total")
ax2.set_xlabel("time [s]")
ax2.set_ylabel("energy [J]")
ax2.set_title(f"Breakdown, {substeps[-1]} substeps")
ax2.legend(frameon=False, fontsize=8)

for ax in (ax1, ax2):
    ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig("out/energy_drift.png", dpi=120)
print("wrote out/energy_drift.png")
