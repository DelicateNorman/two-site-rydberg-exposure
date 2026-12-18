"""Illustration only: the analytic lower bound and the example center."""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm

d = json.loads(Path("example.json").read_text())
phi = np.array(d["phases"], float)
T = float(d["duration"])
h = T / len(phi)
Z = []
for sites in [[0], [1], [0, 1]]:
    H = np.zeros((len(sites) + 1,) * 2, complex)
    y = np.eye(len(sites) + 1, dtype=complex)[:, 0]
    res = [0.0]
    for p in np.exp(1j * phi[:, sites]):
        H[1:, 0] = p * 0.5
        H[0, 1:] = p.conj() * 0.5
        y = expm(-1j * h * H) @ y
        res.append(sum(abs(y[1:]) ** 2))
    Z.append(res)

navy = "#182d48"
teal = "#007267"
rust = "#b34c20"
blue = "#4165ab"
fig, axs = plt.subplots(1, 2, figsize=(10, 4.3))
fig.subplots_adjust(left=0.075, right=0.98, top=0.75, bottom=0.16, wspace=0.31)
fig.text(
    0.05,
    0.907,
    "How much simultaneous illumination is necessary?",
    fontsize=16,
    color=navy,
    weight="bold",
)
fig.text(
    0.05,
    0.824,
    "Left: bound as a function of exposure overlap.   Right: populations at the center of the two-site certificate.",
    fontsize=10.7,
    color=navy,
)
ax = axs[0]
p = np.linspace(0, 1, 501)
f = 2.480079367706997 / (p + (1 - p) / np.sqrt(2))
B = 2.931287735220
p0 = (np.sqrt(2) * 2.480079367706997 / B - 1) / (np.sqrt(2) - 1)
ax.plot(p, f, lw=2.5, color=teal)
ax.axhline(B, color=rust, ls="--")
ax.fill_between(p, f, B, where=f >= B, color="#d3eee7")
ax.vlines(p0, 2.4, B, color=navy, linestyle=":")
ax.scatter([p0], [B], s=32, color=navy, zorder=4)
ax.text(0.565, 2.98, "Global floor B", color=rust)
ax.text(0.125, 2.72, "47.45%", color=navy, weight="bold")
ax.annotate(
    "",
    xy=(p0, 2.75),
    xytext=(0.31, 2.75),
    arrowprops={"arrowstyle": "->", "color": navy},
)
ax.text(0.44, 3.31, "Two-site bound", color=teal)
ax.annotate(
    "",
    xy=(0.33, 3.09),
    xytext=(0.46, 3.28),
    arrowprops={"arrowstyle": "->", "color": teal},
)
ax.set(
    xlim=(0, 1),
    ylim=(2.4, 3.59),
    ylabel="Dimensionless exposure",
    xlabel="Fraction of exposure with both lasers on",
)

ax = axs[1]
u = np.linspace(0, T, len(phi) + 1)
ax.plot(u, Z[2], color=rust, lw=2, label="Input 11")
ax.plot(u, Z[0], color=teal, lw=2.6, label="Input 10")
ax.plot(u, Z[1], color=blue, lw=1.6, ls="--", label="Input 01")
ax.legend(
    frameon=False,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.98),
    ncol=3,
    handlelength=1.4,
    columnspacing=0.75,
    fontsize=9,
)
ax.set(
    ylabel="Excitation probability",
    xlabel="Time in inverse peak Rabi units",
    xlim=(0, T),
    ylim=(0, 1.03),
)
for ax in axs:
    ax.grid(color="#d7dfe7", lw=0.6, zorder=-1)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(colors=navy)
fig.savefig("exposure.png", dpi=168)
