import numpy as np

GROUPS = {
    "C":   (0, 0, 0),
    "D":   (1, 0, 0),
    "Z":   (0, 1, 1),
    "DZ":  (1, 1, 1),
    "DEX": (0, 0, 1),
}

T_START = -17.0
T_END = 42.0
DEX_WINDOW = (-3.0, 9.0)
V0 = 0.01

PRIORS = {
    "a":      (0.3, 1.0),
    "c0":     (0.6, 1.5),
    "phi_dex": (0.7, 0.98),
    "phi_H":  (0.2, 0.8),
    "k_IV":   (0.2, 2.0),
    "k_IH":   (0.02, 0.3),
    "k_I":    (0.1, 0.5),
    "phi_dI": (0.3, 0.9),
    "k_RH":   (0.05, 0.5),
    "k_RI":   (0.1, 1.0),
    "k_RV":   (0.1, 1.0),
    "k_R":    (0.3, 2.0),
    "rho_A":  (0.02, 0.2),
    "k_AR":   (0.02, 0.3),
    "k_F":    (0.003, 0.03),
    "omega":  (0.3, 2.0),
    "m":      (0.4, 0.9),
    "k_N":    (0.2, 2.0),
    "theta_T": (0.1, 0.6),
    "rho_L":  (0.005, 0.05),
    "k_L":    (0.002, 0.03),
    "omega_L": (0.3, 2.0),
    "v_L":    (0.5, 4.0),
    "k_dex":  (0.0005, 0.02),
    "kappa_H": (0.05, 0.4),
    "kappa_I": (0.1, 0.6),
    "k_P":    (0.03, 0.3),
    "theta_P": (0.1, 0.6),
    "nu":     (0.3, 1.0),
    "gamma0": (0.1, 0.5),
    "b":      (0.5, 4.0),
}
K_FR = 0.002
GAMMA_X_MAX = 1.0

OUTPUTS = ["V", "I", "R", "A", "F", "L", "P", "T", "N", "Mc", "Gam", "Sigma"]


def draw_priors(n, rng):
    names = list(PRIORS)
    lo = np.log([PRIORS[k][0] for k in names])
    hi = np.log([PRIORS[k][1] for k in names])
    u = rng.random((n, len(names)))
    vals = np.exp(lo + u * (hi - lo))
    p = {k: vals[:, i] for i, k in enumerate(names)}
    p["gamma_x"] = rng.random(n) * GAMMA_X_MAX
    return p


def nominal(n=1):
    p = {k: np.full(n, np.sqrt(lo * hi)) for k, (lo, hi) in PRIORS.items()}
    p["gamma_x"] = np.zeros(n)
    return p


def _algebraic(s, p, H):
    T = s["L"] * (1 - p["kappa_H"] * H) * (1 - p["kappa_I"] * s["I"] / (1 + s["I"]))
    Mc = 1 - p["m"] * s["F"]
    N = Mc * (1 + p["theta_T"] * (T - 1)) / (1 + p["k_N"] * s["R"])
    N = np.maximum(N, 1e-6)
    Gam = p["gamma0"] + (1 - p["gamma0"]) * s["P"]
    Sigma = (N + p["b"] * s["I"]) / Gam
    return T, Mc, N, Gam, Sigma


def _rhs(t, s, p, flags):
    diabetic, infected, dex = flags
    H = diabetic * (1 - np.exp(-np.maximum(t - T_START, 0) / 2.0))
    d = float(dex and DEX_WINDOW[0] <= t <= DEX_WINDOW[1])
    clear = p["c0"] * (1 - p["phi_dex"] * d) * (1 - p["phi_H"] * H)
    out = {}
    out["V"] = p["a"] * s["V"] * (1 - s["V"]) - clear * s["V"]
    prod_I = (p["k_IV"] * s["V"] + p["k_IH"] * H) * (1 - p["phi_dI"] * d)
    out["I"] = prod_I - p["k_I"] * s["I"]
    Aeff = np.maximum(s["A"], 0.1)
    out["R"] = (p["k_RH"] * H + p["k_RI"] * s["I"] + p["k_RV"] * s["V"]
                + p["gamma_x"] * H * s["V"] - p["k_R"] * Aeff * s["R"])
    out["A"] = p["rho_A"] * (1 - s["A"]) - p["k_AR"] * s["R"] * s["A"]
    out["F"] = p["k_F"] * (s["R"] + p["omega"] * s["I"]) * (1 - s["F"]) - K_FR * s["F"]
    out["L"] = (p["rho_L"] * (1 - s["L"])
                - (p["k_L"] * (s["R"] + p["omega_L"] * s["I"] + p["v_L"] * s["V"])
                   + p["k_dex"] * d) * s["L"])
    T, Mc, N, Gam, Sigma = _algebraic(s, p, H)
    Pstar = (1 + p["theta_P"] * (T - 1)) * N ** p["nu"]
    out["P"] = p["k_P"] * (Pstar - s["P"])
    return out, H


def simulate(p, group, dt=0.1, record_days=None):
    flags = GROUPS[group]
    n = len(next(iter(p.values())))
    s = {"V": np.zeros(n), "I": np.zeros(n), "R": np.zeros(n), "A": np.ones(n),
         "F": np.zeros(n), "L": np.ones(n), "P": np.ones(n)}
    if record_days is None:
        record_days = np.arange(0, int(T_END) + 1)
    rec = {k: np.zeros((n, len(record_days))) for k in OUTPUTS}
    sigma_max = np.full(n, -np.inf)
    nsteps = int(round((T_END - T_START) / dt))
    rec_idx = {int(round((day - T_START) / dt)): j for j, day in enumerate(record_days)}
    keys = list(s)
    for step in range(nsteps + 1):
        t = T_START + step * dt
        if abs(t) < dt / 2 and flags[1]:
            s["V"] = np.where(s["V"] < V0, V0, s["V"])
        if step in rec_idx or t >= -1e-9:
            Hh = flags[0] * (1 - np.exp(-max(t - T_START, 0) / 2.0))
            T, Mc, N, Gam, Sigma = _algebraic(s, p, Hh)
            if step in rec_idx:
                j = rec_idx[step]
                for k in ("V", "I", "R", "A", "F", "L", "P"):
                    rec[k][:, j] = s[k]
                rec["T"][:, j], rec["Mc"][:, j], rec["N"][:, j] = T, Mc, N
                rec["Gam"][:, j], rec["Sigma"][:, j] = Gam, Sigma
            if t >= -1e-9:
                sigma_max = np.maximum(sigma_max, Sigma)
        if step == nsteps:
            break
        k1, _ = _rhs(t, s, p, flags)
        s2 = {k: s[k] + 0.5 * dt * k1[k] for k in keys}
        k2, _ = _rhs(t + dt / 2, s2, p, flags)
        s3 = {k: s[k] + 0.5 * dt * k2[k] for k in keys}
        k3, _ = _rhs(t + dt / 2, s3, p, flags)
        s4 = {k: s[k] + dt * k3[k] for k in keys}
        k4, _ = _rhs(t + dt, s4, p, flags)
        for k in keys:
            s[k] = s[k] + dt / 6 * (k1[k] + 2 * k2[k] + 2 * k3[k] + k4[k])
        s["V"] = np.clip(s["V"], 0, 1)
        s["A"] = np.clip(s["A"], 0, 1)
        s["F"] = np.clip(s["F"], 0, 1)
        s["L"] = np.clip(s["L"], 0, 1)
    rec["Sigma_max"] = sigma_max
    return rec
