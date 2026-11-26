import io
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "05_results")
FIG = os.environ.get("FIG_DIR") or os.path.abspath(os.path.join(ROOT, "..", "figures"))
os.makedirs(os.path.join(FIG, "TIFF_600dpi"), exist_ok=True)

TARGETS = ["PDE5A1", "eNOS", "CYP11A1", "CYP17A1", "NS2B-NS3pro", "NS5-MTase"]
AXIS_COL = {"PDE5A1": "#0072B2", "eNOS": "#0072B2", "CYP11A1": "#D55E00", "CYP17A1": "#D55E00",
            "NS2B-NS3pro": "#009E73", "NS5-MTase": "#009E73"}
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
})
KNOWN = {"Sildenafil": "PDE5A1", "Tadalafil": "PDE5A1", "cGMP": "PDE5A1", "L-Arginine": "eNOS",
         "NOHA": "eNOS", "L-NAME": "eNOS", "Cholesterol": "CYP11A1", "Pregnenolone": "CYP17A1",
         "Progesterone": "CYP17A1", "Abiraterone": "CYP17A1", "SAM": "NS5-MTase", "Sinefungin": "NS5-MTase"}


def letter(ax, txt, dx=-0.12, dy=1.08):
    ax.text(dx, dy, txt, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")


def save(fig, name):
    buf = io.BytesIO()
    fig.savefig(buf, dpi=600, format="png")
    plt.close(fig)
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    im.save(os.path.join(FIG, "TIFF_600dpi", f"{name}.tif"), format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    im.resize((im.width // 2, im.height // 2), Image.LANCZOS).save(os.path.join(FIG, f"{name}.png"), dpi=(300, 300))
    print("saved", name, im.size)


def fig_s1():
    rv = pd.read_csv(os.path.join(RES, "redock_revalidation.csv"))
    g = rv.groupby("target", sort=False)
    top, best = g.top_rmsd.mean().reindex(TARGETS), g.best_rmsd.mean().reindex(TARGETS)
    top_sd, best_sd = g.top_rmsd.std().reindex(TARGETS), g.best_rmsd.std().reindex(TARGETS)
    rank = g.first_near_native_rank.mean().reindex(TARGETS)
    gap = g.score_gap.mean().reindex(TARGETS)
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 75 * MM), gridspec_kw=dict(wspace=0.35, left=0.1, right=0.99, bottom=0.27, top=0.9))
    ax = axs[0]
    x = np.arange(len(TARGETS))
    ax.bar(x - 0.19, top, 0.36, yerr=top_sd, color="#9ECAE1", edgecolor="black", lw=0.4, capsize=2, label="Top-ranked pose")
    ax.bar(x + 0.19, best, 0.36, yerr=best_sd, color="#FDAE6B", edgecolor="black", lw=0.4, capsize=2, hatch="////", label="Best retained pose")
    ax.axhline(2, color="black", lw=0.8, ls=(0, (3, 2)))
    ax.set_xticks(x)
    ax.set_xticklabels(TARGETS, rotation=35, ha="right")
    ax.set_ylabel("Heavy-atom RMSD to the crystal pose (Å)")
    ax.legend(frameon=False, loc="upper right")
    letter(ax, "A", dx=-0.16)
    ax = axs[1]
    ax.bar(x, gap, 0.6, color=[AXIS_COL[t] for t in TARGETS], edgecolor="black", lw=0.4)
    for xi, (gp, rk) in enumerate(zip(gap, rank)):
        ax.text(xi, gp + 0.01, f"rank {rk:.1f}" if rk > 1 else "rank 1", ha="center", fontsize=6)
    ax.set_xticks(x)
    ax.set_xticklabels(TARGETS, rotation=35, ha="right")
    ax.set_ylabel("Score gap between top pose and\nfirst near-native pose (kcal/mol)")
    ax.set_ylim(0, 0.5)
    letter(ax, "B")
    save(fig, "Supplementary_Figure_S1_Docking_redocking")


def fig_s2():
    A = pd.read_csv(os.path.join(RES, "affinity_matrix.csv"), index_col=0)[TARGETS]
    R = pd.read_csv(os.path.join(RES, "specificity_residuals.csv"), index_col=0)[TARGETS]
    order = sorted(A.index, key=lambda l: (list(KNOWN).index(l) if l in KNOWN else 99, l))
    A, R = A.loc[order], R.loc[order]
    ps = pd.read_csv(os.path.join(RES, "panel_summary.csv"))
    ha = ps.drop_duplicates("ligand").set_index("ligand")["heavy_atoms"]
    fig = plt.figure(figsize=(180 * MM, 105 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.95], wspace=0.5, left=0.17, right=0.985, bottom=0.28, top=0.92)
    for k, (M, title, cmap, lim, lab) in enumerate((
            (A, "Vina affinity", "viridis_r", None, "kcal/mol"),
            (R, "Size-corrected residual", "RdBu", 4.5, "kcal/mol"))):
        ax = fig.add_subplot(gs[0, k])
        kw = dict(vmin=-lim, vmax=lim) if lim else {}
        im = ax.imshow(M.values, cmap=cmap, aspect="auto", **kw)
        ax.set_xticks(range(len(TARGETS)))
        ax.set_xticklabels(TARGETS, rotation=45, ha="right")
        ax.set_yticks(range(len(M)))
        ax.set_yticklabels(M.index if k == 0 else [], fontsize=6)
        for i, lig in enumerate(M.index):
            if lig in KNOWN:
                j = TARGETS.index(KNOWN[lig])
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="black", lw=1.2))
        cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.32, orientation="horizontal")
        cb.ax.tick_params(labelsize=6)
        cb.set_label(lab, fontsize=6.3)
        ax.set_title(title, loc="left")
        letter(ax, "AB"[k], dx=-0.55 if k == 0 else -0.08)
        ax.spines[:].set_visible(False)
    ax = fig.add_subplot(gs[0, 2])
    for t in TARGETS:
        ax.scatter([ha[l] for l in A.index], A[t], s=9, color=AXIS_COL[t], alpha=0.75, lw=0)
    x = np.repeat([ha[l] for l in A.index], len(TARGETS))
    y = A.values.ravel()
    r = np.corrcoef(x, y)[0, 1]
    b = np.polyfit(x, y, 1)
    xs = np.linspace(x.min(), x.max(), 10)
    ax.plot(xs, np.polyval(b, xs), color="black", lw=0.9, ls=(0, (3, 2)))
    ax.text(0.97, 0.05, f"r = {r:.2f}", transform=ax.transAxes, ha="right", fontsize=7)
    ax.set_xlabel("Heavy atoms")
    ax.set_ylabel("Vina affinity (kcal/mol)")
    letter(ax, "C", dx=-0.25)
    save(fig, "Supplementary_Figure_S2_Docking_specificity")


if __name__ == "__main__":
    fig_s1()
    fig_s2()
