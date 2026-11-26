import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from targets import TARGET_ORDER, TARGETS

ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "05_results", "vina_vs_vinardo")
d = pd.read_csv(os.path.join(OUT, "redock_per_seed.csv"))

INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e3e2dd"
COL = {"Vina": "#2a78d6", "Vinardo": "#eb6834"}
MARK = {"Vina": "o", "Vinardo": "D"}
OFF = {"Vina": -0.17, "Vinardo": 0.17}
JIT = [-0.07, 0.0, 0.07]
YMAX = 11.0

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})
fig, axes = plt.subplots(2, 1, figsize=(6.6, 6.0), sharex=True)
labels = [f"{t}\n({TARGETS[t]['pdb']}, {TARGETS[t]['ref_ligand'][0]})" for t in TARGET_ORDER]

for ax, col, title in ((axes[0], "top_rmsd", "A  Top-ranked pose"),
                       (axes[1], "best_rmsd", "B  Best of the nine retained poses")):
    ax.axhline(2.0, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=1)
    ax.text(5.62, 2.0, "2 Å", va="bottom", ha="right", color=MUTED, fontsize=8)
    for sf in ("Vina", "Vinardo"):
        g = d[d.scoring == sf]
        n_ok = int((g[col] <= 2).sum())
        for i, t in enumerate(TARGET_ORDER):
            v = g[g.target == t].sort_values("seed")[col].tolist()
            xs = [i + OFF[sf] + j for j in JIT]
            ax.plot([i + OFF[sf] - 0.11, i + OFF[sf] + 0.11], [sum(v) / 3] * 2,
                    color=COL[sf], lw=2, alpha=0.9, zorder=2, solid_capstyle="round")
            ax.scatter(xs, v, s=24, marker=MARK[sf], facecolor=COL[sf], edgecolor="#fcfcfb",
                       linewidth=0.8, zorder=3,
                       label=f"{sf}: {n_ok}/18 runs ≤ 2 Å" if i == 0 else None)
    ax.set_ylim(0, YMAX)
    ax.set_ylabel("RMSD to crystal pose (Å)")
    ax.set_title(title, loc="left", fontsize=10, fontweight="bold", color=INK)
    ax.yaxis.grid(True, color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="upper left", frameon=False, fontsize=8.5, handletextpad=0.4)

axes[1].set_xticks(range(len(TARGET_ORDER)))
axes[1].set_xticklabels(labels, fontsize=8)
axes[1].set_xlim(-0.6, len(TARGET_ORDER) - 0.4)
fig.text(0.01, 0.005, "Each marker is one seed (260805, 191002, 420042); the bar is the mean of the three. "
         "Exhaustiveness 16, nine modes.", fontsize=7.5, color=MUTED, ha="left", va="bottom")
fig.tight_layout(rect=(0, 0.025, 1, 1))
fig.savefig(os.path.join(OUT, "figura_redocking_vina_vs_vinardo.png"), dpi=300, facecolor="white")
fig.savefig(os.path.join(OUT, "figura_redocking_vina_vs_vinardo.svg"), facecolor="white")
print("figure written")
