import io
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from PIL import Image

HERE = Path(__file__).parent
RES = HERE / "results"
FIG = HERE.parent / "figures"
(FIG / "TIFF_600dpi").mkdir(parents=True, exist_ok=True)

COL = {"C": "#4D4D4D", "D": "#0072B2", "Z": "#009E73", "DZ": "#D55E00", "DEX": "#CC79A7"}
LAB = {"C": "Control", "D": "Diabetes", "Z": "ZIKV", "DZ": "Diabetes + ZIKV", "DEX": "Dexamethasone"}
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.2, "ytick.major.size": 2.2, "lines.linewidth": 1.2,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
})


def letter(ax, txt, dx=-0.12, dy=1.08):
    ax.text(dx, dy, txt, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")


def save(fig, name):
    buf = io.BytesIO()
    fig.savefig(buf, dpi=600, format="png")
    plt.close(fig)
    buf.seek(0)
    im = Image.open(buf).convert("RGB")
    im.save(FIG / "TIFF_600dpi" / f"{name}.tif", format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    im.resize((im.width // 2, im.height // 2), Image.LANCZOS).save(FIG / f"{name}.png", dpi=(300, 300))
    print("saved", name, im.size)


def load_acc(name="M0"):
    z = np.load(RES / f"accepted_{name}.npz")
    return {k: z[k] for k in z.files}


def scheme(ax):
    ax.set_xlim(0, 190)
    ax.set_ylim(3, 70)
    ax.axis("off")
    W, Hh = 32, 10
    c = [2, 40, 78, 116, 154]
    r = [56, 31, 6]

    def box(col, row, text, measured=False):
        x, y = c[col], r[row]
        ax.add_patch(FancyBboxPatch((x, y), W, Hh, boxstyle="round,pad=0.3,rounding_size=1.5",
                                    fc="#FDE9D9" if measured else "white",
                                    ec="#B35400" if measured else "#666666",
                                    lw=0.9 if measured else 0.7, ls="-" if measured else (0, (3, 2))))
        ax.text(x + W / 2, y + Hh / 2, text, ha="center", va="center", fontsize=6.3, linespacing=1.05)

    def arrow(p, q, kind="-|>", col="#333333", rad=0.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle=kind, mutation_scale=6, lw=0.75, color=col,
                                     connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))

    box(0, 0, "Hyperglycemia (STZ)", True)
    box(0, 1, "ZIKV inoculum")
    box(0, 2, "Dexamethasone\n(day -3 to 9)")
    box(1, 0, "Inflammation")
    box(1, 1, "Viral burden")
    box(2, 0, "Oxidative stress")
    box(2, 1, "Leydig capacity", True)
    box(2, 2, "Testosterone", True)
    box(3, 0, "Antioxidant reserve", True)
    box(3, 1, "Cavernous\nremodeling", True)
    box(3, 2, "Penile NO", True)
    box(4, 1, "PDE5 activity\n(cGMP clearance)")
    box(4, 2, "Instability index\n(priapism-like)", True)

    arrow((34, 63), (40, 63))
    arrow((34, 58), (46, 41), col="#0072B2")
    arrow((34, 36), (40, 36))
    arrow((34, 11), (46, 31), col="#7F7F7F")
    ax.text(40.5, 22.5, "less viral\nclearance", fontsize=5.4, color="#555555", ha="left", va="center")
    arrow((56, 41), (56, 56))
    arrow((72, 61), (78, 61))
    arrow((116, 61), (110, 61), kind="-[", col="#444444")
    arrow((72, 36), (78, 36))
    arrow((94, 56), (94, 41))
    arrow((108, 56), (122, 41))
    arrow((94, 31), (94, 16))
    arrow((110, 11), (116, 11))
    arrow((132, 31), (132, 16))
    arrow((148, 10), (160, 31))
    arrow((170, 31), (170, 16))
    ax.text(150, 62, "Main pathways only.\nFilled: measured in this study.\nDashed: model-only states.",
            fontsize=5.6, color="#444444", va="center", ha="left", linespacing=1.15)
    ax.text(130, -3, "", fontsize=1)


def concordance(ax, summ, ho_m0):
    rows = [
        ("Penile NO lower in D, Z and DZ\n(28 and 42 dpi)", 100, "fit"),
        ("Cavernous tissue lower in D, Z and DZ", 100, "fit"),
        ("Testosterone lower in D, Z and DZ", 100, "fit"),
        ("Testosterone: D and DZ below Z\nat 28 dpi", 100, "fit"),
        ("Longer viremia with hyperglycemia\n(previous study)", 100, "fit"),
        ("Instability only in DZ\n(priapism-like episodes)", 100 * ho_m0, "held"),
        ("Same, without inflammatory\nNO burst term", 100 * summ["held_out_without_burst_term"], "held"),
    ]
    y = np.arange(len(rows))[::-1]
    for yi, (lab, v, kind) in zip(y, rows):
        if kind == "fit":
            ax.barh(yi, v, color="#DDDDDD", edgecolor="#777777", hatch="////", lw=0.5, height=0.62)
        else:
            ax.barh(yi, v, color="#D55E00" if v > 50 else "#BBBBBB", edgecolor="black", lw=0.5, height=0.62)
        ax.text(v + 2, yi + (0.0 if kind == "held" else 0.0), f"{v:.0f}%", va="center", fontsize=6.3)
    ax.set_yticks(y)
    ax.set_yticklabels([r_[0] for r_ in rows], fontsize=6.1)
    ax.set_xlim(0, 135)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Accepted parameter sets reproducing the pattern (%)")
    ax.axhline(1.5, color="#999999", lw=0.5, ls=(0, (2, 2)))
    ax.text(117, 0.5, "held out", ha="right", va="center", fontsize=5.8, color="#B35400")
    ax.text(-1.05, 1.08, "C", transform=ax.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")


def trajectories(axs):
    z = np.load(RES / "trajectories_accepted_M0.npz")
    days = z["days"]
    names = {"N": "Penile NO\n(fraction of control)", "Mc": "Cavernous tissue\n(fraction of control)",
             "T": "Testosterone\n(fraction of control)"}
    for ax, var in zip(axs, ("N", "Mc", "T")):
        c = z["C_" + var][1]
        for g in ("D", "Z", "DZ"):
            lo, med, hi = z[f"{g}_{var}"] / c
            ax.fill_between(days, lo, hi, color=COL[g], alpha=0.18, lw=0)
            ax.plot(days, med, color=COL[g], label=LAB[g])
        ax.axhline(1, color=COL["C"], lw=0.8, ls=(0, (4, 3)))
        for d in (28, 42):
            ax.axvline(d, color="#999999", lw=0.5, ls=":")
        ax.set_xlim(0, 42)
        ax.set_ylim(0, 1.08)
        ax.set_xticks([0, 14, 28, 42])
        ax.set_xlabel("Days post-infection")
        ax.set_ylabel(names[var])
    axs[0].legend(frameon=False, loc="lower left", handlelength=1.4, borderaxespad=0.2)
    letter(axs[0], "B", dx=-0.38, dy=1.12)


def instability(ax, acc):
    data = [acc[f"s_{g}_Sigma_max"] for g in ("C", "D", "Z", "DZ")]
    bp = ax.boxplot(data, positions=range(4), widths=0.55, whis=(5, 95), showfliers=False,
                    patch_artist=True, medianprops=dict(color="black", lw=1.0))
    for patch, g in zip(bp["boxes"], ("C", "D", "Z", "DZ")):
        patch.set_facecolor(COL[g]); patch.set_alpha(0.55); patch.set_edgecolor("black"); patch.set_linewidth(0.5)
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10, 20])
    ax.set_yticklabels(["1", "2", "5", "10", "20"])
    ax.set_xticks(range(4))
    ax.set_xticklabels(["C", "D", "Z", "DZ"])
    ax.set_ylabel("Peak instability index (control = 1)")
    ax.text(3.45, 24, "priapism-like\nepisodes\nobserved", ha="right", va="bottom", fontsize=5.8, color="#B35400")
    ax.set_ylim(0.7, 90)
    letter(ax, "D", dx=-0.3, dy=1.12)


def interaction(ax_top, ax_bot):
    ic = pd.read_csv(RES / "interaction_contrasts.csv")
    m0 = ic[(ic.variant == "M0") & (ic.day.astype(str) == "42")].set_index("variable")
    names = {"N": "Penile NO", "Mc": "Cavernous tissue", "T": "Testosterone", "P": "PDE5 activity"}
    ypos = np.arange(len(names))[::-1]
    for y, (k, lab) in zip(ypos, names.items()):
        r = m0.loc[k]
        ax_top.errorbar(100 * r.S_median, y, xerr=[[100 * (r.S_median - r.S_p05)], [100 * (r.S_p95 - r.S_median)]],
                        fmt="o", color="#333333", ms=3.5, capsize=2, elinewidth=0.9)
    ax_top.axvline(0, color="#999999", lw=0.7, ls=(0, (3, 3)))
    ax_top.set_yticks(ypos)
    ax_top.set_yticklabels(list(names.values()))
    ax_top.set_xlabel("Interaction contrast at 42 dpi\n(percentage points of control)")
    ax_top.set_xlim(-40, 40); ax_top.set_xticks([-40, -20, 0, 20, 40])
    letter(ax_top, "E", dx=-0.47, dy=1.2)
    r = ic[(ic.variant == "M0") & (ic.variable == "Sigma_max")].iloc[0]
    ax_bot.errorbar(r.S_median, 0, xerr=[[r.S_median - r.S_p05], [r.S_p95 - r.S_median]], fmt="D",
                    color="#D55E00", ms=4, capsize=2, elinewidth=0.9)
    ax_bot.axvline(0, color="#999999", lw=0.7, ls=(0, (3, 3)))
    ax_bot.set_yticks([0]); ax_bot.set_yticklabels(["Instability\nindex"])
    ax_bot.set_ylim(-0.8, 0.8)
    ax_bot.set_xlim(-2, 10)
    ax_bot.set_xlabel("Interaction contrast (index units)")


LABEL_P = {"a": "Viral replication rate", "phi_H": "Clearance lost to hyperglycemia", "c0": "Immune clearance rate",
           "b": "Inflammatory NO burst", "k_I": "Inflammation decay", "k_IV": "Inflammation from virus",
           "k_IH": "Inflammation from hyperglycemia", "k_R": "ROS clearance", "k_L": "Leydig loss rate",
           "k_F": "Collagen deposition rate", "m": "Tissue replaced by collagen", "k_AR": "Antioxidant depletion",
           "k_P": "PDE5 turnover rate", "gamma0": "PDE5-independent cGMP clearance", "k_N": "NO loss to ROS",
           "k_dex": "Dexamethasone effect on Leydig cells", "phi_dex": "Clearance lost to dexamethasone",
           "omega": "Weight of inflammation on collagen", "k_RI": "ROS from inflammation", "rho_A": "Antioxidant recovery",
           "phi_dI": "Dexamethasone anti-inflammatory effect", "kappa_H": "Hyperglycemia effect on testosterone",
           "k_RH": "ROS from hyperglycemia", "theta_T": "Androgen support of NO", "rho_L": "Leydig recovery rate",
           "nu": "PDE5 response to NO (exponent)", "v_L": "Viral effect on Leydig cells",
           "omega_L": "Weight of inflammation on Leydig cells", "kappa_I": "Inflammation effect on testosterone",
           "theta_P": "Androgen support of PDE5", "k_RV": "ROS from virus"}


def sensitivity(ax):
    s = pd.read_csv(RES / "prcc_prior.csv", index_col=0)["Sigma_ratio"]
    top = s.reindex(s.abs().sort_values(ascending=False).index)[:8][::-1]
    ax.barh(range(len(top)), top.values, color=["#D55E00" if v > 0 else "#0072B2" for v in top.values],
            edgecolor="black", lw=0.4, height=0.65)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels([LABEL_P.get(k, k) for k in top.index], fontsize=6)
    ax.axvline(0, color="black", lw=0.6)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Partial rank correlation with\nDZ-specific instability")
    letter(ax, "F", dx=-1.0, dy=1.12)


def fig8():
    summ = json.load(open(RES / "analysis_summary.json"))
    acc = load_acc("M0")
    fig = plt.figure(figsize=(180 * MM, 245 * MM))
    gs = fig.add_gridspec(4, 12, height_ratios=[0.78, 0.8, 0.85, 0.95], hspace=0.7, wspace=3.4,
                          left=0.085, right=0.985, top=0.975, bottom=0.055)
    axA = fig.add_subplot(gs[0, :])
    scheme(axA)
    axA.text(-0.005, 1.02, "A", transform=axA.transAxes, fontsize=10, fontweight="bold", va="top", ha="left")
    axs = [fig.add_subplot(gs[1, i:i + 3]) for i in (0, 4, 8)]
    trajectories(axs)
    sub = gs[2, 0:8].subgridspec(1, 2, width_ratios=[1.25, 1], wspace=0.05)
    axC = fig.add_subplot(sub[0, 1])
    concordance(axC, summ, summ["held_out_M0"]["fraction"])
    axD = fig.add_subplot(gs[2, 9:12])
    instability(axD, acc)
    sub2 = gs[3, 1:6].subgridspec(2, 1, height_ratios=[4, 1.3], hspace=0.95)
    interaction(fig.add_subplot(sub2[0]), fig.add_subplot(sub2[1]))
    axF = fig.add_subplot(gs[3, 8:12])
    sensitivity(axF)
    save(fig, "Figure_7_In_silico_analysis")


def figS4():
    post = pd.read_csv(RES / "posterior_vs_prior.csv")
    summ = json.load(open(RES / "analysis_summary.json"))
    m0 = post[post.variant == "M0"].sort_values("ks_vs_prior", ascending=True)
    fig = plt.figure(figsize=(180 * MM, 95 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.5, 0.8, 0.9], wspace=0.55, left=0.30, right=0.985, bottom=0.18, top=0.92)
    ax = fig.add_subplot(gs[0, 0])
    ax.barh(range(len(m0)), m0.ks_vs_prior, color="#888888", edgecolor="black", lw=0.3, height=0.7)
    ax.set_yticks(range(len(m0)))
    ax.set_yticklabels([LABEL_P.get(k, k) for k in m0.parameter], fontsize=5.4)
    ax.set_xlabel("Shift of the accepted sets from the prior\n(Kolmogorov-Smirnov statistic)")
    letter(ax, "A", dx=-1.0, dy=1.05)
    ax = fig.add_subplot(gs[0, 1])
    acc = [summ["calibration"]["M0"]["acceptance_rate"] * 100, summ["calibration"]["M1"]["acceptance_rate"] * 100]
    ax.bar([0, 1], acc, color=["#0072B2", "#D55E00"], edgecolor="black", lw=0.5, width=0.6)
    for i, v in enumerate(acc):
        ax.text(i, v + 0.015, f"{v:.2f}%", ha="center", fontsize=6.5)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["M0\nno extra\ninteraction", "M1\nextra\ninteraction"])
    ax.set_ylabel("Parameter sets accepted (%)")
    ax.set_ylim(0, 0.8)
    letter(ax, "B", dx=-0.45, dy=1.05)
    ax = fig.add_subplot(gs[0, 2])
    g = load_acc("M1")["p_gamma_x"]
    ax.hist(g, bins=15, range=(0, 1), color="#BBBBBB", edgecolor="black", lw=0.4)
    ax.axhline(len(g) / 15, color="#D55E00", lw=1.0, ls=(0, (3, 2)))
    ax.text(0.97, 0.97, "dashed: prior", transform=ax.transAxes, ha="right", va="top", fontsize=6, color="#D55E00")
    ax.set_xlabel("Explicit interaction term\n(accepted sets)")
    ax.set_ylabel("Parameter sets (n)")
    letter(ax, "C", dx=-0.4, dy=1.05)
    save(fig, "Supplementary_Figure_S4_Model_calibration")


def figS5():
    z = np.load(RES / "trajectories_accepted_M0.npz")
    days = z["days"]
    fig, axs = plt.subplots(2, 3, figsize=(180 * MM, 110 * MM))
    spec = [("V", "Viral burden (fraction of capacity)", False),
            ("I", "Inflammation (excess)", False),
            ("R", "Oxidative stress (excess)", False),
            ("P", "PDE5 activity (fraction of control)", True),
            ("T", "Testosterone (fraction of control)", True),
            ("F", "Collagen excess (fraction)", False)]
    for ax, (var, lab, rel) in zip(axs.ravel(), spec):
        for g in ("C", "D", "Z", "DZ", "DEX"):
            lo, med, hi = z[f"{g}_{var}"] / (z["C_" + var][1] if rel else 1.0)
            ax.fill_between(days, lo, hi, color=COL[g], alpha=0.14, lw=0)
            ax.plot(days, med, color=COL[g], label=LAB[g], lw=1.0, ls=(0, (3, 2)) if g in ("C", "DEX") else "-")
        ax.set_xlim(0, 42)
        ax.set_xlabel("Days post-infection")
        ax.set_ylabel(lab, fontsize=6.3)
    axs[0, 0].legend(frameon=False, fontsize=5.8, loc="upper right")
    for ax, l in zip(axs.ravel(), "ABCDEF"):
        letter(ax, l, dx=-0.3, dy=1.1)
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.11, top=0.95, wspace=0.42, hspace=0.45)
    save(fig, "Supplementary_Figure_S5_Model_states")


if __name__ == "__main__":
    fig8()
    figS4()
    figS5()
