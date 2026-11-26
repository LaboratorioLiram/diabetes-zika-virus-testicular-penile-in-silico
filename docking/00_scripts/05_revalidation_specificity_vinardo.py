import importlib.util
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from targets import TARGETS, TARGET_ORDER, SEEDS

spec = importlib.util.spec_from_file_location("an", os.path.join(HERE, "04_analyze_vinardo.py"))
AN = importlib.util.module_from_spec(spec)
spec.loader.exec_module(AN)

ROOT = os.path.dirname(HERE)
DOCK = os.path.join(ROOT, "04_docking_vinardo")
RES = os.path.join(ROOT, "05_results_vinardo")

KNOWN = {
    "Sildenafil": "PDE5A1", "Tadalafil": "PDE5A1", "cGMP": "PDE5A1",
    "L-Arginine": "eNOS", "NOHA": "eNOS", "L-NAME": "eNOS",
    "Cholesterol": "CYP11A1", "Pregnenolone": "CYP17A1", "Progesterone": "CYP17A1",
    "Abiraterone": "CYP17A1", "SAM": "NS5-MTase", "Sinefungin": "NS5-MTase",
}


def redock_poses():
    rows = []
    for key in TARGET_ORDER:
        cfg = TARGETS[key]
        code = cfg["ref_ligand"][0]
        ref = AN.crystal_ligand(key)
        for seed in SEEDS:
            mol, affs = AN.poses_from_pdbqt(os.path.join(DOCK, key, f"REF_{code}_s{seed}.pdbqt"))
            for i in range(mol.GetNumConformers()):
                rows.append(dict(target=key, seed=seed, pose=i + 1, affinity=affs[i],
                                 rmsd=AN.best_rmsd(AN.pose_at(mol, i), ref)))
    return pd.DataFrame(rows)


def revalidation(poses):
    out = []
    for (key, seed), g in poses.groupby(["target", "seed"], sort=False):
        g = g.sort_values("pose")
        near = g[g.rmsd <= 2.0]
        first = near.iloc[0] if len(near) else None
        out.append(dict(
            target=key, seed=seed, poses=len(g),
            top_affinity=g.affinity.iloc[0], top_rmsd=g.rmsd.iloc[0],
            best_rmsd=g.rmsd.min(),
            first_near_native_rank=int(first.pose) if first is not None else None,
            first_near_native_affinity=float(first.affinity) if first is not None else None,
            score_gap=float(first.affinity - g.affinity.iloc[0]) if first is not None else None,
        ))
    return pd.DataFrame(out)


def specificity():
    ps = pd.read_csv(os.path.join(RES, "panel_summary.csv"))
    A = ps.pivot(index="ligand", columns="target", values="affinity_mean")[TARGET_ORDER]
    R = A.sub(A.mean(axis=1), axis=0).sub(A.mean(axis=0), axis=1) + A.values.mean()
    return A, R, ps


def recovery(M, n_perm=20000, seed=1):
    rows, hits = [], 0
    for lig, tgt in KNOWN.items():
        rank = int(M.loc[lig].rank()[tgt])
        rows.append(dict(compound=lig, known_target=tgt, rank=rank, best_target=M.loc[lig].idxmin()))
        hits += rank == 1
    rng = np.random.default_rng(seed)
    null = rng.binomial(len(KNOWN), 1 / M.shape[1], n_perm)
    return pd.DataFrame(rows), hits, float((null >= hits).mean())


def main():
    poses = redock_poses()
    poses.to_csv(os.path.join(RES, "redock_poses.csv"), index=False)
    rv = revalidation(poses)
    rv.to_csv(os.path.join(RES, "redock_revalidation.csv"), index=False)

    A, R, ps = specificity()
    A.to_csv(os.path.join(RES, "affinity_matrix.csv"))
    R.to_csv(os.path.join(RES, "specificity_residuals.csv"))
    rec_raw, hits_raw, p_raw = recovery(A)
    rec_res, hits_res, p_res = recovery(R)
    table = rec_raw.merge(rec_res, on=["compound", "known_target"], suffixes=("_raw", "_corrected"))
    table.to_csv(os.path.join(RES, "known_target_recovery.csv"), index=False)

    ha = ps.drop_duplicates("ligand").set_index("ligand")["heavy_atoms"].loc[A.index]
    pooled_r = float(np.corrcoef(np.repeat(ha.values, A.shape[1]), A.values.ravel())[0, 1])
    per_target = {t: float(np.corrcoef(ha.values, A[t].values)[0, 1]) for t in TARGET_ORDER}

    per = rv.groupby("target", sort=False).agg(
        top_rmsd=("top_rmsd", "mean"), best_rmsd=("best_rmsd", "mean"),
        rank=("first_near_native_rank", "mean"), gap=("score_gap", "mean"))
    summary = dict(
        top1_success=int((per.top_rmsd <= 2).sum()), best_retained_success=int((per.best_rmsd <= 2).sum()),
        n_targets=len(per), mean_top_rmsd=float(per.top_rmsd.mean()), mean_best_rmsd=float(per.best_rmsd.mean()),
        known_target_top1_raw=hits_raw, p_raw=p_raw,
        known_target_top1_corrected=hits_res, p_corrected=p_res, n_known=len(KNOWN),
        expected_by_chance=len(KNOWN) / A.shape[1],
        pooled_r_heavy_atoms_affinity=pooled_r, per_target_r=per_target,
    )
    json.dump(summary, open(os.path.join(RES, "revalidation_summary.json"), "w"), indent=2)
    print(per.round(2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
