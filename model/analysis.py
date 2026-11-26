import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import model as M
import calibrate as C

HERE = Path(__file__).parent
OUT = HERE / "results"
rng = np.random.default_rng(C.SEED + 1)


def load(name):
    z = np.load(OUT / f"accepted_{name}.npz")
    p = {k[2:]: z[k] for k in z.files if k.startswith("p_")}
    s = {}
    for k in z.files:
        if k.startswith("s_"):
            _, g, var = k.split("_", 2)
            s.setdefault(g, {})[var] = z[k]
    return p, s


def q(x, lo=5, hi=95):
    return float(np.median(x)), float(np.percentile(x, lo)), float(np.percentile(x, hi))


def prcc(X, y):
    R = np.column_stack([stats.rankdata(X[:, i]) for i in range(X.shape[1])])
    ry = stats.rankdata(y)
    out = []
    for i in range(R.shape[1]):
        others = np.delete(R, i, axis=1)
        A = np.column_stack([np.ones(len(ry)), others])
        res_x = R[:, i] - A @ np.linalg.lstsq(A, R[:, i], rcond=None)[0]
        res_y = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
        out.append(np.corrcoef(res_x, res_y)[0, 1])
    return np.array(out)


def main():
    summ = json.load(open(OUT / "calibration_summary.json"))
    res = {"calibration": summ}

    p0, s0 = load("M0")
    p1, s1 = load("M1")
    n0, n1 = len(p0["a"]), len(p1["a"])
    res["n_accepted"] = {"M0": n0, "M1": n1}

    for name, s in (("M0", s0), ("M1", s1)):
        pred = C.prediction_held_out(s)
        res[f"held_out_{name}"] = {"fraction": float(pred.mean()), "n": int(len(pred))}
        sig = {g: q(s[g]["Sigma_max"]) for g in ("C", "D", "Z", "DZ", "DEX")}
        res[f"sigma_max_{name}"] = sig

    rows = []
    for g in ("D", "Z", "DZ", "DEX"):
        for j, day in ((1, 28), (2, 42)):
            for var in ("N", "Mc", "T", "P", "Gam", "L", "V", "I", "R", "A", "F"):
                x = s0[g][var][:, j]
                if var in ("N", "Mc", "T", "P", "Gam", "L", "A"):
                    x = x / s0["C"][var][:, j]
                m, lo, hi = q(x)
                rows.append(dict(group=g, day=day, variable=var, median=m, p05=lo, p95=hi))
        m, lo, hi = q(s0[g]["Sigma_max"])
        rows.append(dict(group=g, day="max", variable="Sigma", median=m, p05=lo, p95=hi))
    pd.DataFrame(rows).to_csv(OUT / "outcomes_accepted_M0.csv", index=False)

    ic = []
    for name, s in (("M0", s0), ("M1", s1)):
        for var in ("N", "Mc", "T", "P", "F"):
            for j, day in ((1, 28), (2, 42)):
                f = lambda g: s[g][var][:, j] / (s["C"][var][:, j] if var in ("N", "Mc", "T", "P") else 1.0)
                S = f("DZ") - f("D") - f("Z") + f("C")
                if var in ("N", "Mc", "T", "P"):
                    S = S - 0.0
                m, lo, hi = q(S)
                ic.append(dict(variant=name, variable=var, day=day, S_median=m, S_p05=lo, S_p95=hi,
                               frac_synergistic=float((S < 0).mean() if var in ("N", "Mc", "T", "P") else (S > 0).mean())))
        S = s["DZ"]["Sigma_max"] - s["D"]["Sigma_max"] - s["Z"]["Sigma_max"] + s["C"]["Sigma_max"]
        m, lo, hi = q(S)
        ic.append(dict(variant=name, variable="Sigma_max", day="max", S_median=m, S_p05=lo, S_p95=hi,
                       frac_synergistic=float((S > 0).mean())))
    pd.DataFrame(ic).to_csv(OUT / "interaction_contrasts.csv", index=False)

    rows = []
    prior_rng = np.random.default_rng(7)
    prior_draw = M.draw_priors(50_000, prior_rng)
    for name, p in (("M0", p0), ("M1", p1)):
        for k in list(M.PRIORS) + ["gamma_x"]:
            if name == "M0" and k == "gamma_x":
                continue
            ks = stats.ks_2samp(p[k], prior_draw[k]).statistic
            m, lo, hi = q(p[k])
            pm, plo, phi = q(prior_draw[k])
            rows.append(dict(variant=name, parameter=k, prior_low=(M.PRIORS[k][0] if k in M.PRIORS else 0.0),
                             prior_high=(M.PRIORS[k][1] if k in M.PRIORS else M.GAMMA_X_MAX),
                             post_median=m, post_p05=lo, post_p95=hi, ks_vs_prior=float(ks)))
    pd.DataFrame(rows).to_csv(OUT / "posterior_vs_prior.csv", index=False)

    g = p1["gamma_x"]
    res["gamma_x"] = dict(median=float(np.median(g)), p05=float(np.percentile(g, 5)), p95=float(np.percentile(g, 95)),
                          ks_vs_uniform=float(stats.kstest(g, "uniform").statistic),
                          frac_below_0_1=float((g < 0.1).mean()))
    res["acceptance_ratio_M1_over_M0"] = summ["M1"]["acceptance_rate"] / summ["M0"]["acceptance_rate"]

    n = 6000
    pr = M.draw_priors(n, rng)
    pr["gamma_x"] = np.zeros(n)
    sims = {g: M.simulate(pr, g, record_days=C.DAYS) for g in ("C", "D", "Z", "DZ")}
    keys = list(M.PRIORS)
    X = np.column_stack([np.log(pr[k]) for k in keys])
    targets = {
        "Sigma_DZ_max": sims["DZ"]["Sigma_max"],
        "Sigma_ratio": sims["DZ"]["Sigma_max"] / np.maximum(sims["D"]["Sigma_max"], sims["Z"]["Sigma_max"]),
        "T_DZ_42": sims["DZ"]["T"][:, 2],
        "N_DZ_42": sims["DZ"]["N"][:, 2],
        "Mc_DZ_42": sims["DZ"]["Mc"][:, 2],
        "V_DZ_28": sims["DZ"]["V"][:, 1],
    }
    sens = pd.DataFrame({k: prcc(X, v) for k, v in targets.items()}, index=keys)
    sens.to_csv(OUT / "prcc_prior.csv")
    Xa = np.column_stack([np.log(p0[k]) for k in keys])
    pa = {"Sigma_ratio": s0["DZ"]["Sigma_max"] / np.maximum(s0["D"]["Sigma_max"], s0["Z"]["Sigma_max"]),
          "T_DZ_42": s0["DZ"]["T"][:, 2], "N_DZ_42": s0["DZ"]["N"][:, 2]}
    sens_a = pd.DataFrame({k: prcc(Xa, v) for k, v in pa.items()}, index=keys)
    sens_a.to_csv(OUT / "prcc_accepted.csv")

    rob = {}
    base_T = M.T_START
    for label, tstart, dt in (("t_STZ=-10", -10.0, 0.1), ("t_STZ=-24", -24.0, 0.1), ("dt=0.05", base_T, 0.05)):
        M.T_START = tstart
        sim = {g: M.simulate(p0, g, dt=dt, record_days=C.DAYS) for g in C.GROUP_LIST}
        fit = C.constraint_fit(sim)
        pred = C.prediction_held_out(sim)
        rob[label] = dict(frac_still_fit=float(fit.mean()),
                          held_out_among_all=float(pred.mean()),
                          held_out_among_fit=float(pred[fit].mean()) if fit.any() else None)
    M.T_START = base_T
    res["robustness"] = rob

    pb = {k: v.copy() for k, v in p0.items()}
    pb["b"] = np.zeros_like(pb["b"])
    simb = {g: M.simulate(pb, g, record_days=C.DAYS) for g in ("C", "D", "Z", "DZ")}
    res["held_out_without_burst_term"] = float(C.prediction_held_out(simb).mean())

    days = np.arange(0, 43)
    traj = {}
    for g in C.GROUP_LIST:
        r = M.simulate(p0, g, record_days=days)
        traj[g] = {k: np.percentile(r[k], [5, 50, 95], axis=0) for k in ("N", "Mc", "T", "P", "V", "I", "R", "Sigma", "F")}
    np.savez_compressed(OUT / "trajectories_accepted_M0.npz",
                        **{f"{g}_{k}": v for g, d in traj.items() for k, v in d.items()}, days=days)

    json.dump(res, open(OUT / "analysis_summary.json", "w"), indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
