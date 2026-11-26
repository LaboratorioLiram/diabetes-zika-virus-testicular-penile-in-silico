import json
import sys
import time
from pathlib import Path

import numpy as np

import model as M

HERE = Path(__file__).parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

SEED = 260805
N_DRAWS = 120_000
CHUNK = 20_000
DAYS = np.array([14, 28, 42])
MARGIN = 0.90
WITHIN_Z = 0.95
GROUP_LIST = ["C", "D", "Z", "DZ", "DEX"]


def snapshots(p):
    return {g: M.simulate(p, g, record_days=DAYS) for g in GROUP_LIST}


def constraint_fit(sim):
    ok = np.ones(len(sim["C"]["N"]), dtype=bool)
    for g in ("D", "Z", "DZ"):
        for j in (1, 2):
            for var in ("N", "Mc", "T"):
                ok &= sim[g][var][:, j] <= MARGIN * sim["C"][var][:, j]
            ok &= sim[g]["T"][:, j] >= 0.15
            ok &= sim[g]["N"][:, j] >= 0.15
    ok &= sim["D"]["T"][:, 1] <= WITHIN_Z * sim["Z"]["T"][:, 1]
    ok &= sim["DZ"]["T"][:, 1] <= WITHIN_Z * sim["Z"]["T"][:, 1]
    ok &= sim["DZ"]["V"][:, 1] >= 3.0 * np.maximum(sim["Z"]["V"][:, 1], 1e-6)
    ok &= sim["DZ"]["V"][:, 1] >= 0.02
    return ok


def prediction_held_out(sim):
    other = np.maximum(sim["D"]["Sigma_max"], sim["Z"]["Sigma_max"])
    return (sim["DZ"]["Sigma_max"] >= 1.25 * other) & (sim["DZ"]["Sigma_max"] >= 1.5)


def run_variant(name, draws_all, gamma_zero):
    keep_p, keep_snap = [], []
    n_fit = n_pred = 0
    n_total = 0
    for i0 in range(0, N_DRAWS, CHUNK):
        sl = slice(i0, i0 + CHUNK)
        p = {k: v[sl].copy() for k, v in draws_all.items()}
        if gamma_zero:
            p["gamma_x"] = np.zeros_like(p["gamma_x"])
        sim = snapshots(p)
        fit = constraint_fit(sim)
        pred = prediction_held_out(sim)
        n_total += len(fit)
        n_fit += int(fit.sum())
        n_pred += int((fit & pred).sum())
        idx = np.where(fit)[0]
        keep_p.append({k: v[idx] for k, v in p.items()})
        keep_snap.append({g: {k: v[idx] for k, v in sim[g].items()} for g in GROUP_LIST})
        print(f"  {name} chunk {i0 // CHUNK + 1}: accepted {int(fit.sum())}", flush=True)
    acc_p = {k: np.concatenate([c[k] for c in keep_p]) for k in keep_p[0]}
    acc_s = {g: {k: np.concatenate([c[g][k] for c in keep_snap]) for k in keep_snap[0][g]}
             for g in GROUP_LIST}
    return acc_p, acc_s, dict(n_total=n_total, n_fit=n_fit, n_fit_and_pred=n_pred)


def main():
    rng = np.random.default_rng(SEED)
    draws = M.draw_priors(N_DRAWS, rng)
    summary = {}
    for name, gzero in (("M0", True), ("M1", False)):
        t0 = time.time()
        acc_p, acc_s, counts = run_variant(name, draws, gzero)
        counts["acceptance_rate"] = counts["n_fit"] / counts["n_total"]
        counts["seconds"] = round(time.time() - t0, 1)
        summary[name] = counts
        flat = {f"p_{k}": v for k, v in acc_p.items()}
        for g in GROUP_LIST:
            for k, v in acc_s[g].items():
                flat[f"s_{g}_{k}"] = v
        np.savez_compressed(OUT / f"accepted_{name}.npz", **flat)
        print(name, counts, flush=True)
    summary["settings"] = dict(seed=SEED, n_draws=N_DRAWS, margin=MARGIN, within_Z=WITHIN_Z,
                               days=DAYS.tolist(), t_start=M.T_START, dex_window=M.DEX_WINDOW)
    json.dump(summary, open(OUT / "calibration_summary.json", "w"), indent=2)


if __name__ == "__main__":
    main()
