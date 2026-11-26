import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MODEL_DIR = HERE.parent / "model"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(MODEL_DIR))
import model as M
import calibrate as C

z = np.load(MODEL_DIR / "results" / "accepted_M0.npz")
p0 = {k[2:]: z[k] for k in z.files if k.startswith("p_")}
st = {}
for k in z.files:
    if k.startswith("s_"):
        _, g, var = k.split("_", 2)
        st.setdefault(g, {})[var] = z[k]
n = len(p0["a"])
print("accepted sets (M0):", n)

chk = M.simulate(p0, "DZ", record_days=C.DAYS)
assert np.allclose(chk["N"][:, 2], st["DZ"]["N"][:, 2]), "stored states differ from re-simulation"

sD, sZ, sDZ = (st[g]["Sigma_max"] for g in ("D", "Z", "DZ"))
other = np.maximum(sD, sZ)
rows = []
for ratio in (1.0, 1.1, 1.25, 1.5, 2.0):
    for a in (1.0, 1.5, 2.0, 3.0):
        rows.append(dict(block="criterion", ratio=ratio, abs_min=a,
                         fraction=float(np.mean((sDZ >= ratio * other) & (sDZ >= a)))))
for th in (1.5, 2.0, 3.0, 4.0):
    rows.append(dict(block="absolute_cutoff", cutoff=th, D_above=float(np.mean(sD >= th)),
                     Z_above=float(np.mean(sZ >= th)), DZ_above=float(np.mean(sDZ >= th)),
                     DZ_only=float(np.mean((sDZ >= th) & (other < th)))))

orig_alg = M._algebraic


def variant(mode):
    def alg(s, p, H):
        T, Mc, N, Gam, Sigma = orig_alg(s, p, H)
        if mode == "inflammation_only":
            Sigma = 1 + p["b"] * s["I"]
        elif mode == "no_PDE5":
            Sigma = N + p["b"] * s["I"]
        return T, Mc, N, Gam, Sigma
    return alg


for mode, label in (("orig", "index as defined: (N + b I) / Gamma"),
                    ("inflammation_only", "inflammation only: 1 + b I"),
                    ("no_PDE5", "without PDE5 (Gamma = 1): N + b I")):
    M._algebraic = orig_alg if mode == "orig" else variant(mode)
    sm = {g: M.simulate(p0, g, record_days=C.DAYS) for g in ("C", "D", "Z", "DZ")}
    rows.append(dict(block="index_definition", index=label,
                     fraction=float(C.prediction_held_out(sm).mean()),
                     median_D=float(np.median(sm["D"]["Sigma_max"])),
                     median_Z=float(np.median(sm["Z"]["Sigma_max"])),
                     median_DZ=float(np.median(sm["DZ"]["Sigma_max"]))))
M._algebraic = orig_alg
pb = {k: v.copy() for k, v in p0.items()}
pb["b"] = np.zeros(n)
sm = {g: M.simulate(pb, g, record_days=C.DAYS) for g in ("C", "D", "Z", "DZ")}
rows.append(dict(block="index_definition", index="burst term removed (b = 0)",
                 fraction=float(C.prediction_held_out(sm).mean()),
                 median_D=float(np.median(sm["D"]["Sigma_max"])),
                 median_Z=float(np.median(sm["Z"]["Sigma_max"])),
                 median_DZ=float(np.median(sm["DZ"]["Sigma_max"]))))
pd.DataFrame(rows).to_csv(OUT / "S13_heldout_sensitivity.csv", index=False)

rows = []
for var in ("N", "Mc", "T", "P"):
    for j, day in ((1, 28), (2, 42)):
        c = st["C"][var][:, j]
        D, Zz, DZ = (st[g][var][:, j] / c for g in ("D", "Z", "DZ"))
        add = (DZ - D - Zz + 1) * 100
        ratio = DZ / (D * Zz)
        rows.append(dict(variable=var, dpi=day,
                         add_median=np.median(add), add_p05=np.percentile(add, 5), add_p95=np.percentile(add, 95),
                         add_frac_stronger=float(np.mean(add < 0)),
                         mult_median=np.median(ratio), mult_p05=np.percentile(ratio, 5),
                         mult_p95=np.percentile(ratio, 95), mult_frac_stronger=float(np.mean(ratio < 1))))
pd.DataFrame(rows).to_csv(OUT / "S14_interaction_scales.csv", index=False)

rows = []
for kfr in (0.002, 0.01, 0.03, 0.1):
    M.K_FR = kfr
    sm = {g: M.simulate(p0, g, record_days=C.DAYS) for g in C.GROUP_LIST}
    rows.append(dict(block="K_FR", value=kfr, fraction_still_within_constraints=float(C.constraint_fit(sm).mean())))
M.K_FR = 0.002

prior_orig = M.PRIORS["k_dex"]
C.N_DRAWS = 40_000
for kmax in (0.02, 0.1, 0.3):
    M.PRIORS["k_dex"] = (0.0005, kmax)
    draws = M.draw_priors(C.N_DRAWS, np.random.default_rng(11))
    _, s, cnt = C.run_variant("M0", draws, True)
    T42 = s["DEX"]["T"][:, 2] / s["C"]["T"][:, 2]
    rows.append(dict(block="k_dex_prior_max", value=kmax, accepted=cnt["n_fit"],
                     acceptance_pct=100 * cnt["n_fit"] / C.N_DRAWS,
                     DEX_testosterone_42dpi_median=float(np.median(T42)),
                     DEX_p05=float(np.percentile(T42, 5)), DEX_p95=float(np.percentile(T42, 95))))
M.PRIORS["k_dex"] = prior_orig
pd.DataFrame(rows).to_csv(OUT / "S15_structural_assumptions.csv", index=False)
print("done ->", OUT)
