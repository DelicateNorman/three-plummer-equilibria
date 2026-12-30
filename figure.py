"""Parametric branches of equilibria for a regular triangle."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def H(t):
    return 3 * (t**5 + t**4 + t**3 + 2 * t * t - t - 1) / ((t + 1) * (t**3 + 2) ** 2)


def S(t):
    return (t**3 - 1) / (t**3 + 2)


eta = 1.44884564713452
fig, ax = plt.subplots(figsize=(11, 2.75))
fig.subplots_adjust(left=0.10, right=0.975, bottom=0.22, top=0.95)
sea = "#006059"
rust = "#AD452B"
ink = "#173048"
for t, color in [
    (np.linspace(0.6, 1, 201), rust),
    (np.linspace(1, eta, 201), rust),
    (np.geomspace(eta, 300, 350), sea),
]:
    ax.plot(H(t), S(t), lw=2.9, color=color)
ax.axhline(0, color=ink, lw=1.5)
for k in [0.5, H(eta)]:
    ax.axvline(k, color="#849AA3", lw=1.0, ls="--", zorder=-4)
ax.scatter([0.5, H(eta)], [0, S(eta)], s=53, zorder=4, c=ink, edgecolors="white")
ax.text(0.10, 0.7, "Off-center maxima", fontsize=13, color=sea, fontweight="bold")
ax.text(0.575, -0.36, "Saddles", fontsize=13, color=rust, fontweight="bold")
ax.annotate(
    "",
    xy=(0.658, 0.195),
    xytext=(0.64, -0.24),
    arrowprops={"arrowstyle": "->", "color": rust, "lw": 1.1},
)
ax.text(0.155, 0.078, "Center", fontsize=12, color=ink)
ax.set(
    ylim=(-0.48, 1.08),
    xlim=(0, 0.9),
    yticks=[-0.4, 0, 0.5, 1.0],
    xticks=[0, 0.25, 0.5, H(eta), 0.9],
)
ax.set_xticklabels(["0", ".25", ".5", r"$h_*^2$", ".9"])
ax.set_xlabel(r"Squared core radius  $h^2$", color=ink, fontsize=12)
ax.set_ylabel(r"Median coordinate  $s$", color=ink, fontsize=12)
ax.spines[["right", "top"]].set_visible(False)
ax.tick_params(colors=ink, labelsize=11)
fig.savefig("branches.png", dpi=150)
