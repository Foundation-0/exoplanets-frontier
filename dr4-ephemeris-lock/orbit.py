"""Fit a radial-velocity orbit whose period and phase are fixed by transits. Needs numpy only."""
import math
import numpy as np

GAIA_T0 = 2455197.5          # obs_time_rv is BJD(TCB) minus this
KMS_SUN = 212.9              # (2 pi G Msun / 1 d)^(1/3) in km/s
MJ = 9.5458e-4               # Jupiter mass in Msun


def fit(t, v, e, P, T0):
    """v = gamma - K sin(phi) + C cos(phi). Errors are inflated when the fit is worse than they allow."""
    ph = 2 * np.pi * (((t - T0) / P) % 1.0)
    A = np.column_stack([np.ones_like(t), -np.sin(ph), np.cos(ph)])
    w = 1.0 / e**2
    N = A.T @ (A * w[:, None])
    try:
        cov = np.linalg.inv(N)
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(cov)) or np.linalg.cond(N) > 1e10:
        return None
    x = cov @ (A.T @ (w * v))
    r = v - A @ x
    chi2 = float(np.sum(w * r * r))
    n = len(t)
    c2r = chi2 / max(n - 3, 1)
    s2 = max(1.0, c2r)
    m0 = np.sum(w * v) / np.sum(w)
    chi0 = float(np.sum(w * (v - m0) ** 2))
    sd = np.sqrt(np.diag(cov) * s2)
    return dict(gamma=x[0], K=x[1], C=x[2], sK=sd[1], sC=sd[2], S=x[1] / sd[1], SC=x[2] / sd[2],
                chi2r=c2r, dchi2=(chi0 - chi2) / s2, n=n)


def min_loo(t, v, e, P, T0, sign=1.0):
    """Smallest sign*S when any one velocity is left out."""
    out = []
    keep = np.ones(len(t), bool)
    for i in range(len(t)):
        keep[i] = False
        f = fit(t[keep], v[keep], e[keep], P, T0)
        keep[i] = True
        out.append(sign * f["S"] if f else -np.inf)
    return min(out)


def wrong_period_rank(t, v, e, P, S, rng, n=200):
    """Fraction of fits at wrong periods whose |S| reaches the observed |S|."""
    u = rng.uniform(0.05, 0.20, n) * rng.choice([-1, 1], n)
    hits = tot = 0
    for ui in u:
        Pi = P * (1 + ui)
        f = fit(t, v, e, Pi, rng.uniform(0, Pi))
        if f:
            tot += 1
            hits += abs(f["S"]) >= abs(S)
    return hits / max(tot, 1)


def mass(K, P, M1):
    """Companion mass in Msun for K in km/s, P in days, edge-on circular orbit. K <= 0 gives 0."""
    if K <= 0:
        return 0.0
    lo, hi = 0.0, 1e4
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if KMS_SUN * P ** (-1 / 3) * m / (M1 + m) ** (2 / 3) < K:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def detection(t, v, e, P, T0, rng, scale=1.0, either_sign=False):
    """Apply the detection rules of PROTOCOL.md. Returns (fit, sign) where sign is +1, -1 or 0 (none)."""
    f = fit(t, v, e, P, T0)
    if f is None:
        return None, 0
    f = dict(f, sK=f["sK"] * scale, sC=f["sC"] * scale, S=f["S"] / scale, SC=f["SC"] / scale,
             dchi2=f["dchi2"] / scale**2)
    sign = 0
    if abs(f["S"]) >= 5 and abs(f["C"]) <= 0.5 * abs(f["K"]):
        sg = math.copysign(1, f["K"])
        f["loo"] = min_loo(t, v, e, P, T0, sg) / scale
        f["wrong"] = wrong_period_rank(t, v, e, P, f["S"] * scale, rng)
        if f["loo"] >= 4 and f["wrong"] <= 0.02:
            sign = int(sg)
    return f, sign
