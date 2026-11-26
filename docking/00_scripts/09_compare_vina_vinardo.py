import argparse
import importlib.util
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from targets import TARGETS, TARGET_ORDER, PANEL, SEEDS

ROOT = os.path.dirname(HERE)

ap = argparse.ArgumentParser()
ap.add_argument("--vina-res", default=os.path.join(ROOT, "05_results"))
ap.add_argument("--vina-dock", default=os.path.join(ROOT, "04_docking"))
ap.add_argument("--vinardo-res", default=os.path.join(ROOT, "05_results_vinardo"))
ap.add_argument("--vinardo-dock", default=os.path.join(ROOT, "04_docking_vinardo"))
ap.add_argument("--out", default=os.path.join(ROOT, "05_results", "vina_vs_vinardo"))
args = ap.parse_args()
OUT = args.out
os.makedirs(OUT, exist_ok=True)

spec = importlib.util.spec_from_file_location(
    "rv", os.path.join(HERE, "05_revalidation_specificity.py"))
RV = importlib.util.module_from_spec(spec)
spec.loader.exec_module(RV)
KNOWN = RV.KNOWN
parse_log_modes = RV.AN.parse_log_modes

SF = {"Vina": (args.vina_res, args.vina_dock),
      "Vinardo": (args.vinardo_res, args.vinardo_dock)}
LIGS = [p[0] for p in PANEL]
ROLE = {p[0]: p[2] for p in PANEL}
THRESHOLDS = [1.5, 2.0, 2.5, 3.0]


def centred(A):
    return A.sub(A.mean(axis=1), axis=0).sub(A.mean(axis=0), axis=1) + A.values.mean()


def load(sf):
    res, dock = SF[sf]
    ps = pd.read_csv(os.path.join(res, "panel_summary.csv"))
    A = ps.pivot(index="ligand", columns="target", values="affinity_mean")
    A = A.loc[LIGS, TARGET_ORDER]
    seed_A = {}
    for seed in SEEDS:
        M = pd.DataFrame(index=LIGS, columns=TARGET_ORDER, dtype=float)
        for t in TARGET_ORDER:
            for lig in LIGS:
                modes = parse_log_modes(os.path.join(dock, t, f"{lig}_s{seed}.log"))
                M.loc[lig, t] = min(modes)
        seed_A[seed] = M
    rv = pd.read_csv(os.path.join(res, "redock_revalidation.csv"))
    poses = pd.read_csv(os.path.join(res, "redock_poses.csv"))
    summ = json.load(open(os.path.join(res, "revalidation_summary.json")))
    an = json.load(open(os.path.join(res, "analysis_summary.json")))
    return dict(ps=ps, A=A, R=centred(A), seed_A=seed_A, rv=rv, poses=poses,
                summ=summ, an=an)


D = {sf: load(sf) for sf in SF}


def redock_tables():
    seed_rows, tgt_rows = [], []
    for sf in SF:
        rv = D[sf]["rv"]
        for _, r in rv.iterrows():
            seed_rows.append(dict(scoring=sf, target=r.target, seed=int(r.seed),
                                  top_rmsd=r.top_rmsd, best_rmsd=r.best_rmsd,
                                  first_near_native_rank=r.first_near_native_rank,
                                  score_gap=r.score_gap, top_affinity=r.top_affinity))
    seed_df = pd.DataFrame(seed_rows)
    for t in TARGET_ORDER:
        row = dict(target=t, pdb=TARGETS[t]["pdb"], ligand=TARGETS[t]["ref_ligand"][0])
        for sf in SF:
            g = seed_df[(seed_df.scoring == sf) & (seed_df.target == t)]
            row[f"{sf}_top_rmsd_mean"] = g.top_rmsd.mean()
            row[f"{sf}_top_rmsd_by_seed"] = "/".join(f"{x:.2f}" for x in g.top_rmsd)
            row[f"{sf}_best_rmsd_mean"] = g.best_rmsd.mean()
            row[f"{sf}_best_rmsd_by_seed"] = "/".join(f"{x:.2f}" for x in g.best_rmsd)
            row[f"{sf}_first_near_native_rank"] = g.first_near_native_rank.mean()
            row[f"{sf}_score_gap"] = g.score_gap.mean()
        tgt_rows.append(row)
    return seed_df, pd.DataFrame(tgt_rows)


seed_df, tgt_df = redock_tables()
seed_df.to_csv(os.path.join(OUT, "redock_per_seed.csv"), index=False)
tgt_df.round(3).to_csv(os.path.join(OUT, "redock_per_target.csv"), index=False)


def sign_test(a, b):
    d = np.asarray(a) - np.asarray(b)
    pos, neg = int((d > 0).sum()), int((d < 0).sum())
    n = pos + neg
    p = float(stats.binomtest(pos, n, 0.5).pvalue) if n else 1.0
    return pos, neg, p


def boot_ci(d, n=20000, seed=1):
    rng = np.random.default_rng(seed)
    d = np.asarray(d)
    m = rng.choice(d, (n, len(d))).mean(axis=1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


redock = {}
for sf in SF:
    g = seed_df[seed_df.scoring == sf]
    per_t = g.groupby("target", sort=False).agg(top=("top_rmsd", "mean"), best=("best_rmsd", "mean"))
    redock[sf] = dict(
        top1_seedmean=int((per_t.top <= 2).sum()),
        best9_seedmean=int((per_t.best <= 2).sum()),
        top1_perseed=int((g.top_rmsd <= 2).sum()),
        best9_perseed=int((g.best_rmsd <= 2).sum()),
        n_perseed=len(g),
        mean_top=float(per_t.top.mean()), median_top=float(per_t.top.median()),
        mean_best=float(per_t.best.mean()), median_best=float(per_t.best.median()),
        sweep_top={th: int((per_t.top <= th).sum()) for th in THRESHOLDS},
        sweep_best={th: int((per_t.best <= th).sum()) for th in THRESHOLDS},
        sweep_top_perseed={th: int((g.top_rmsd <= th).sum()) for th in THRESHOLDS},
        mean_first_nn_rank=float(g.first_near_native_rank.mean()),
        n_nn_found=int(g.first_near_native_rank.notna().sum()),
        mean_score_gap=float(g.score_gap.mean()),
    )

vt = [tgt_df.loc[tgt_df.target == t, "Vina_top_rmsd_mean"].item() for t in TARGET_ORDER]
nt = [tgt_df.loc[tgt_df.target == t, "Vinardo_top_rmsd_mean"].item() for t in TARGET_ORDER]
vb = [tgt_df.loc[tgt_df.target == t, "Vina_best_rmsd_mean"].item() for t in TARGET_ORDER]
nb = [tgt_df.loc[tgt_df.target == t, "Vinardo_best_rmsd_mean"].item() for t in TARGET_ORDER]
paired = dict(
    top=dict(zip(("vina_lower", "vinardo_lower", "p_sign"), sign_test(nt, vt)),
             mean_diff_vina_minus_vinardo=float(np.mean(np.subtract(vt, nt))),
             ci95=boot_ci(np.subtract(vt, nt))),
    best=dict(zip(("vina_lower", "vinardo_lower", "p_sign"), sign_test(nb, vb)),
              mean_diff_vina_minus_vinardo=float(np.mean(np.subtract(vb, nb))),
              ci95=boot_ci(np.subtract(vb, nb))),
)

rec_rows, rec = [], {}
for sf in SF:
    A, R = D[sf]["A"], D[sf]["R"]
    raw, h_raw, p_raw = RV.recovery(A)
    cor, h_cor, p_cor = RV.recovery(R)
    per_seed = []
    for seed in SEEDS:
        Ms = D[sf]["seed_A"][seed]
        per_seed.append((RV.recovery(Ms)[1], RV.recovery(centred(Ms))[1]))
    rec[sf] = dict(
        hits_raw=h_raw, p_raw=p_raw, hits_corrected=h_cor, p_corrected=p_cor,
        mean_rank_raw=float(raw["rank"].mean()), mean_rank_corrected=float(cor["rank"].mean()),
        top2_raw=int((raw["rank"] <= 2).sum()), top2_corrected=int((cor["rank"] <= 2).sum()),
        per_seed_raw=[x[0] for x in per_seed], per_seed_corrected=[x[1] for x in per_seed],
        table=raw.merge(cor, on=["compound", "known_target"], suffixes=("_raw", "_corrected")))
tab = rec["Vina"]["table"].merge(rec["Vinardo"]["table"], on=["compound", "known_target"],
                                 suffixes=("_Vina", "_Vinardo"))
tab = tab[["compound", "known_target", "rank_raw_Vina", "rank_raw_Vinardo", "best_target_raw_Vina",
           "best_target_raw_Vinardo", "rank_corrected_Vina", "rank_corrected_Vinardo",
           "best_target_corrected_Vina", "best_target_corrected_Vinardo"]]
tab.to_csv(os.path.join(OUT, "known_target_recovery_compare.csv"), index=False)


def discordant(col):
    v, n = (tab[f"{col}_Vina"] == 1), (tab[f"{col}_Vinardo"] == 1)
    only_v, only_n = int((v & ~n).sum()), int((n & ~v).sum())
    k = only_v + only_n
    p = float(stats.binomtest(only_v, k, 0.5).pvalue) if k else 1.0
    return dict(only_vina=only_v, only_vinardo=only_n, p_exact=p,
                vina_compounds=list(tab.compound[v & ~n]), vinardo_compounds=list(tab.compound[n & ~v]))


rec_disc = dict(raw=discordant("rank_raw"), corrected=discordant("rank_corrected"))

sil_rows = []
for sf in SF:
    A, R = D[sf]["A"], D[sf]["R"]
    col = A["PDE5A1"].sort_values()
    colR = R["PDE5A1"].sort_values()
    seed_ranks = []
    for seed in SEEDS:
        c = D[sf]["seed_A"][seed]["PDE5A1"].rank(method="min")
        seed_ranks.append(int(c["Sildenafil"]))
    sil_rows.append(dict(
        scoring=sf,
        sildenafil_PDE5A1_mean_affinity=round(float(A.loc["Sildenafil", "PDE5A1"]), 3),
        rank_in_PDE5A1_of_16=int(A["PDE5A1"].rank()["Sildenafil"]),
        rank_in_PDE5A1_by_seed="/".join(map(str, seed_ranks)),
        rank_in_PDE5A1_corrected_of_16=int(R["PDE5A1"].rank()["Sildenafil"]),
        tadalafil_rank_PDE5A1=int(A["PDE5A1"].rank()["Tadalafil"]),
        top3_ligands_PDE5A1=", ".join(col.index[:3]),
        sildenafil_target_rank_raw=int(A.loc["Sildenafil"].rank()["PDE5A1"]),
        sildenafil_target_rank_corrected=int(R.loc["Sildenafil"].rank()["PDE5A1"]),
        sildenafil_best_target_raw=A.loc["Sildenafil"].idxmin()))
sil_df = pd.DataFrame(sil_rows)
sil_df.to_csv(os.path.join(OUT, "sildenafil_pde5a1.csv"), index=False)

Av, An = D["Vina"]["A"], D["Vinardo"]["A"]
Rv, Rn = D["Vina"]["R"], D["Vinardo"]["R"]
agree_rows = []
for t in TARGET_ORDER:
    agree_rows.append(dict(level="per target (16 ligands)", name=t,
                           spearman_raw=stats.spearmanr(Av[t], An[t])[0],
                           spearman_corrected=stats.spearmanr(Rv[t], Rn[t])[0],
                           best_ligand_Vina=Av[t].idxmin(), best_ligand_Vinardo=An[t].idxmin()))
for lig in LIGS:
    agree_rows.append(dict(level="per ligand (6 targets)", name=lig,
                           spearman_raw=stats.spearmanr(Av.loc[lig], An.loc[lig])[0],
                           spearman_corrected=stats.spearmanr(Rv.loc[lig], Rn.loc[lig])[0],
                           best_ligand_Vina=Av.loc[lig].idxmin(), best_ligand_Vinardo=An.loc[lig].idxmin()))
agree_rows.append(dict(level="all 96 cells", name="all",
                       spearman_raw=stats.spearmanr(Av.values.ravel(), An.values.ravel())[0],
                       spearman_corrected=stats.spearmanr(Rv.values.ravel(), Rn.values.ravel())[0],
                       best_ligand_Vina="", best_ligand_Vinardo=""))
agree = pd.DataFrame(agree_rows)
agree.round(3).to_csv(os.path.join(OUT, "rank_agreement.csv"), index=False)
per_t = agree[agree.level.str.startswith("per target")]
per_l = agree[agree.level.str.startswith("per ligand")]

def auc(pos, neg):
    return float(np.mean([1.0 if p < n else 0.5 if p == n else 0.0 for p in pos for n in neg]))


wt_rows = []
for t in TARGET_ORDER:
    pos = [c for c, tt in KNOWN.items() if tt == t]
    neg = [c for c, tt in KNOWN.items() if tt != t]
    if not pos:
        continue
    for sf in SF:
        A, R = D[sf]["A"], D[sf]["R"]
        order = A[t].sort_values().index.tolist()
        wt_rows.append(dict(
            target=t, scoring=sf, n_known=len(pos), n_other=len(neg),
            auc_raw=auc(A.loc[pos, t], A.loc[neg, t]),
            auc_corrected=auc(R.loc[pos, t], R.loc[neg, t]),
            known_in_top3_raw=int(sum(c in pos for c in order[:3])),
            known_ligands=", ".join(pos),
            ranks_of_known_raw=", ".join(f"{c}:{order.index(c) + 1}" for c in pos)))
wt = pd.DataFrame(wt_rows)
wt.round(3).to_csv(os.path.join(OUT, "within_target_ligand_ranking_posthoc.csv"), index=False)
wt_mean = {sf: dict(auc_raw=float(wt[wt.scoring == sf].auc_raw.mean()),
                    auc_corrected=float(wt[wt.scoring == sf].auc_corrected.mean()))
           for sf in SF}

long_rows = []
for t in TARGET_ORDER:
    for lig in LIGS:
        long_rows.append(dict(
            target=t, ligand=lig, role=ROLE[lig],
            vina_mean_affinity=round(Av.loc[lig, t], 3), vinardo_mean_affinity=round(An.loc[lig, t], 3),
            vina_rank_in_target=int(Av[t].rank()[lig]), vinardo_rank_in_target=int(An[t].rank()[lig]),
            vina_residual=round(Rv.loc[lig, t], 3), vinardo_residual=round(Rn.loc[lig, t], 3),
            is_known_target=KNOWN.get(lig) == t))
pd.DataFrame(long_rows).to_csv(os.path.join(OUT, "affinity_matrix_long.csv"), index=False)

top_rows = []
for t in TARGET_ORDER:
    for sf, A in (("Vina", Av), ("Vinardo", An)):
        s = A[t].sort_values()
        top_rows.append(dict(target=t, scoring=sf, top5=", ".join(s.index[:5]),
                             bottom3=", ".join(s.index[-3:])))
pd.DataFrame(top_rows).to_csv(os.path.join(OUT, "top_ligands_per_target.csv"), index=False)

bench_file = os.path.join(ROOT, "05_results", "scoring_benchmark.json")
bench_diff = {}
if os.path.exists(bench_file):
    bench = json.load(open(bench_file))
    for sf, key in (("Vina", "vina"), ("Vinardo", "vinardo")):
        d = []
        for t in TARGET_ORDER:
            top, best, _ = bench[key]["per_target"][t]
            row = tgt_df[tgt_df.target == t].iloc[0]
            d += [abs(top - row[f"{sf}_top_rmsd_mean"]), abs(best - row[f"{sf}_best_rmsd_mean"])]
        bench_diff[sf] = float(max(d))

S = []


def add(group, metric, v, n, note=""):
    S.append(dict(group=group, metric=metric, Vina=v, Vinardo=n, note=note))


rd_v, rd_n = redock["Vina"], redock["Vinardo"]
add("Redocking (6 targets)", "top-1 pose <= 2 A, seed-mean RMSD (n/6)", f"{rd_v['top1_seedmean']}/6", f"{rd_n['top1_seedmean']}/6", "criterion of the manuscript")
add("Redocking (6 targets)", "top-1 pose <= 2 A, per seed run (n/18)", f"{rd_v['top1_perseed']}/18", f"{rd_n['top1_perseed']}/18")
add("Redocking (6 targets)", "pose <= 2 A among the 9 modes, seed-mean (n/6)", f"{rd_v['best9_seedmean']}/6", f"{rd_n['best9_seedmean']}/6")
add("Redocking (6 targets)", "pose <= 2 A among the 9 modes, per seed run (n/18)", f"{rd_v['best9_perseed']}/18", f"{rd_n['best9_perseed']}/18")
add("Redocking (6 targets)", "mean top-1 RMSD (A)", f"{rd_v['mean_top']:.2f}", f"{rd_n['mean_top']:.2f}")
add("Redocking (6 targets)", "median top-1 RMSD (A)", f"{rd_v['median_top']:.2f}", f"{rd_n['median_top']:.2f}")
add("Redocking (6 targets)", "mean best-of-9 RMSD (A)", f"{rd_v['mean_best']:.2f}", f"{rd_n['mean_best']:.2f}")
add("Redocking (6 targets)", "median best-of-9 RMSD (A)", f"{rd_v['median_best']:.2f}", f"{rd_n['median_best']:.2f}")
for th in THRESHOLDS:
    add("Redocking, threshold sweep", f"top-1 <= {th} A, seed-mean (n/6)", f"{rd_v['sweep_top'][th]}/6", f"{rd_n['sweep_top'][th]}/6")
for th in THRESHOLDS:
    add("Redocking, threshold sweep", f"best-of-9 <= {th} A, seed-mean (n/6)", f"{rd_v['sweep_best'][th]}/6", f"{rd_n['sweep_best'][th]}/6")
add("Redocking (6 targets)", "mean rank of the first near-native pose (seed runs where one exists)",
    f"{rd_v['mean_first_nn_rank']:.2f}", f"{rd_n['mean_first_nn_rank']:.2f}")
add("Redocking (6 targets)", "mean score gap, first near-native vs top pose (own scale)",
    f"{rd_v['mean_score_gap']:.2f}", f"{rd_n['mean_score_gap']:.2f}", "different scales; not comparable")
add("Redocking (6 targets)", "paired top-1 RMSD: targets with lower RMSD (Vina/Vinardo/p sign test)",
    f"{paired['top']['vina_lower']}", f"{paired['top']['vinardo_lower']}", f"exact sign p = {paired['top']['p_sign']:.2f}")
add("Redocking (6 targets)", "paired best-of-9 RMSD: targets with lower RMSD (Vina/Vinardo/p sign test)",
    f"{paired['best']['vina_lower']}", f"{paired['best']['vinardo_lower']}", f"exact sign p = {paired['best']['p_sign']:.2f}")
rv_, rn_ = rec["Vina"], rec["Vinardo"]
add("Known-target recovery (12 compounds)", "known target ranked 1st of 6, raw", f"{rv_['hits_raw']}/12", f"{rn_['hits_raw']}/12", f"binomial/permutation p = {rv_['p_raw']:.4f} / {rn_['p_raw']:.4f}")
add("Known-target recovery (12 compounds)", "known target ranked 1st of 6, size-corrected", f"{rv_['hits_corrected']}/12", f"{rn_['hits_corrected']}/12", f"p = {rv_['p_corrected']:.4f} / {rn_['p_corrected']:.4f}")
add("Known-target recovery (12 compounds)", "known target in top 2 of 6, raw", f"{rv_['top2_raw']}/12", f"{rn_['top2_raw']}/12")
add("Known-target recovery (12 compounds)", "known target in top 2 of 6, size-corrected", f"{rv_['top2_corrected']}/12", f"{rn_['top2_corrected']}/12")
add("Known-target recovery (12 compounds)", "mean rank of the known target, raw (1 = best, chance 3.5)", f"{rv_['mean_rank_raw']:.2f}", f"{rn_['mean_rank_raw']:.2f}")
add("Known-target recovery (12 compounds)", "mean rank of the known target, size-corrected", f"{rv_['mean_rank_corrected']:.2f}", f"{rn_['mean_rank_corrected']:.2f}")
add("Known-target recovery (12 compounds)", "top-1 raw, each single seed (3 runs)", "/".join(map(str, rv_["per_seed_raw"])), "/".join(map(str, rn_["per_seed_raw"])), "seeds 260805/191002/420042")
add("Known-target recovery (12 compounds)", "top-1 corrected, each single seed (3 runs)", "/".join(map(str, rv_["per_seed_corrected"])), "/".join(map(str, rn_["per_seed_corrected"])))
s_v, s_n = sil_df.iloc[0], sil_df.iloc[1]
add("Sildenafil", "rank among 16 ligands at PDE5A1 (mean affinity)", f"{s_v.rank_in_PDE5A1_of_16}/16", f"{s_n.rank_in_PDE5A1_of_16}/16")
add("Sildenafil", "rank among 16 ligands at PDE5A1, each seed run", s_v.rank_in_PDE5A1_by_seed, s_n.rank_in_PDE5A1_by_seed)
add("Sildenafil", "rank among 16 ligands at PDE5A1, size-corrected", f"{s_v.rank_in_PDE5A1_corrected_of_16}/16", f"{s_n.rank_in_PDE5A1_corrected_of_16}/16")
add("Sildenafil", "rank of PDE5A1 among the 6 targets (raw / corrected)", f"{s_v.sildenafil_target_rank_raw} / {s_v.sildenafil_target_rank_corrected}", f"{s_n.sildenafil_target_rank_raw} / {s_n.sildenafil_target_rank_corrected}")
add("Sildenafil", "top 3 ligands at PDE5A1", s_v.top3_ligands_PDE5A1, s_n.top3_ligands_PDE5A1)
add("Sildenafil", "mean affinity at PDE5A1 (kcal/mol, scale of each function)", f"{s_v.sildenafil_PDE5A1_mean_affinity:.2f}", f"{s_n.sildenafil_PDE5A1_mean_affinity:.2f}", "NOT comparable between functions")
add("Panel behaviour", "pooled r, affinity vs ligand heavy atoms (scale-free)", f"{D['Vina']['summ']['pooled_r_heavy_atoms_affinity']:.2f}", f"{D['Vinardo']['summ']['pooled_r_heavy_atoms_affinity']:.2f}")
add("Panel behaviour", "seed SD of affinity, mean / max (kcal/mol, own scale)", f"{D['Vina']['an']['mean_seed_sd']:.3f} / {D['Vina']['an']['max_seed_sd']:.3f}", f"{D['Vinardo']['an']['mean_seed_sd']:.3f} / {D['Vinardo']['an']['max_seed_sd']:.3f}", "own scales")
add("Panel behaviour", "mean affinity over the 96 cells (kcal/mol, own scale)", f"{Av.values.mean():.2f}", f"{An.values.mean():.2f}", "NOT comparable between functions")
add("Post hoc: ligand ranking within target", "mean AUC of the known ligands over 5 targets, raw (0.5 = chance)",
    f"{wt_mean['Vina']['auc_raw']:.2f}", f"{wt_mean['Vinardo']['auc_raw']:.2f}", "exploratory, not in the original pipeline")
add("Post hoc: ligand ranking within target", "mean AUC of the known ligands over 5 targets, size-corrected",
    f"{wt_mean['Vina']['auc_corrected']:.2f}", f"{wt_mean['Vinardo']['auc_corrected']:.2f}", "exploratory, not in the original pipeline")
add("Agreement Vina vs Vinardo", "Spearman rho over the 96 cells, raw / corrected", f"{agree.iloc[-1].spearman_raw:.2f}", f"{agree.iloc[-1].spearman_corrected:.2f}", "(columns: raw / corrected)")
add("Agreement Vina vs Vinardo", "mean per-target Spearman over the 16 ligands, raw / corrected", f"{per_t.spearman_raw.mean():.2f}", f"{per_t.spearman_corrected.mean():.2f}", "(columns: raw / corrected)")
add("Agreement Vina vs Vinardo", "mean per-ligand Spearman over the 6 targets, raw / corrected", f"{per_l.spearman_raw.mean():.2f}", f"{per_l.spearman_corrected.mean():.2f}", "(columns: raw / corrected)")
summ_df = pd.DataFrame(S)
summ_df.to_csv(os.path.join(OUT, "summary_metrics.csv"), index=False)

def js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, pd.DataFrame):
        return o.to_dict("records")
    raise TypeError(type(o))


json.dump(dict(redock=redock, paired_redock=paired, within_target_auc_posthoc=wt_mean,
               recovery={k: {kk: vv for kk, vv in v.items() if kk != "table"} for k, v in rec.items()},
               recovery_discordant=rec_disc, sildenafil=sil_df.to_dict("records"),
               agreement_overall=agree.iloc[-1].to_dict(),
               consistency_with_scoring_benchmark_max_abs_diff_A=bench_diff),
          open(os.path.join(OUT, "comparison.json"), "w"), indent=2, default=js)


def md(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


L = ["# Vina vs Vinardo - comparative tables (produced by 09_compare_vina_vinardo.py)", "",
     "Same receptors, ligands (after the protonation fix), boxes, exhaustiveness 16, 9 modes and seeds "
     "260805/191002/420042; Vina v1.2.7 binary with `--scoring vina` or `--scoring vinardo`.",
     "**Absolute affinities of the two functions are on different scales and are not comparable "
     "(no differences or tests on kcal/mol values are made); only ranks and heavy-atom RMSD to the "
     "crystal pose are compared.**", "", "## 1. Summary", "",
     md(["Group", "Metric", "Vina", "Vinardo", "Note"],
        [(r.group, r.metric, r.Vina, r.Vinardo, r.note) for r in summ_df.itertuples()]), "",
     "## 2. Redocking per target (RMSD in A; per-seed values in brackets)", "",
     md(["Target", "Ref. ligand", "Vina top-1", "Vinardo top-1", "Vina best-of-9", "Vinardo best-of-9"],
        [(r.target, r.ligand,
          f"{r.Vina_top_rmsd_mean:.2f} [{r.Vina_top_rmsd_by_seed}]",
          f"{r.Vinardo_top_rmsd_mean:.2f} [{r.Vinardo_top_rmsd_by_seed}]",
          f"{r.Vina_best_rmsd_mean:.2f} [{r.Vina_best_rmsd_by_seed}]",
          f"{r.Vinardo_best_rmsd_mean:.2f} [{r.Vinardo_best_rmsd_by_seed}]") for r in tgt_df.itertuples()]), "",
     f"Paired over the six targets (Vina minus Vinardo): mean top-1 RMSD difference "
     f"{paired['top']['mean_diff_vina_minus_vinardo']:+.2f} A (bootstrap 95% CI "
     f"{paired['top']['ci95'][0]:+.2f} to {paired['top']['ci95'][1]:+.2f}); mean best-of-9 difference "
     f"{paired['best']['mean_diff_vina_minus_vinardo']:+.2f} A (CI {paired['best']['ci95'][0]:+.2f} to "
     f"{paired['best']['ci95'][1]:+.2f}). With six targets neither difference is distinguishable from zero.", "",
     "## 3. Known-target recovery (12 compounds): rank of the known target among the 6 targets", "",
     md(["Compound", "Known target", "Vina raw", "Vinardo raw", "Vina corrected", "Vinardo corrected"],
        [(r.compound, r.known_target, r.rank_raw_Vina, r.rank_raw_Vinardo, r.rank_corrected_Vina,
          r.rank_corrected_Vinardo) for r in tab.itertuples()]), "",
     f"Discordant top-1 compounds, raw: only Vina {rec_disc['raw']['vina_compounds']}, only Vinardo "
     f"{rec_disc['raw']['vinardo_compounds']} (exact sign p = {rec_disc['raw']['p_exact']:.2f}); "
     f"corrected: only Vina {rec_disc['corrected']['vina_compounds']}, only Vinardo "
     f"{rec_disc['corrected']['vinardo_compounds']} (p = {rec_disc['corrected']['p_exact']:.2f}).", "",
     "## 4. Sildenafil at PDE5A1", "",
     md(list(sil_df.columns), [tuple(r) for r in sil_df.itertuples(index=False)]), "",
     "## 4b. Post hoc (exploratory): do the known ligands of a target outrank the known ligands of other targets at that target?", "",
     md(["Target", "Scoring", "Known ligands", "Rank of each known ligand (raw, of 16)", "AUC raw", "AUC corrected"],
        [(r.target, r.scoring, r.known_ligands, r.ranks_of_known_raw, f"{r.auc_raw:.2f}", f"{r.auc_corrected:.2f}")
         for r in wt.itertuples()]), "",
     "NS2B-NS3pro has no known ligand in the panel. AUC 0.5 = chance, 1 = every known ligand better than every other-target compound.", "",
     "## 5. Top-5 ligands per target (own scale; ranks only)", "",
     md(["Target", "Scoring", "Top 5", "Bottom 3"],
        [(r.target, r.scoring, r.top5, r.bottom3) for r in pd.DataFrame(top_rows).itertuples()]), "",
     "## 6. Rank agreement between the two functions", "",
     md(["Level", "Name", "Spearman raw", "Spearman corrected", "Best ligand/target Vina", "Best Vinardo"],
        [(r.level, r.name, f"{r.spearman_raw:.2f}", f"{r.spearman_corrected:.2f}", r.best_ligand_Vina,
          r.best_ligand_Vinardo) for r in agree.itertuples()]), "",
     "## 7. Reproducibility checks", ""]
if bench_diff:
    L.append("Maximum absolute difference between the per-target seed-mean RMSDs of this full "
             "run and the earlier `benchmark_scoring.py` run (same command, same seeds): "
             + ", ".join(f"{k} {v:.4f} A" for k, v in bench_diff.items()) + ".")
open(os.path.join(OUT, "comparison_report.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
print("\n".join(L))
