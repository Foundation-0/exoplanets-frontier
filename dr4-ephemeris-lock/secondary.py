"""Test the prediction of Amendment 2 and count verdicts under swapped ephemerides. Usage: secondary.py EPOCHS.csv"""
import csv, json, sys
from collections import Counter
import numpy as np
from scipy.optimize import least_squares
import analyse, orbit


def kfit(t, v, e, P, T0, sign):
    """Kepler orbit with fixed P. sign=+1: companion in front at T0. sign=-1: companion behind at T0.
    Parameters: h = e sin w, k = e cos w, with K and gamma solved linearly. Returns dict or None."""
    def model(p):
        h, k = p
        ec = np.hypot(h, k)
        if ec > 0.95:
            ec = 0.95
        om = np.arctan2(h, k)
        th = np.pi / 2 if sign > 0 else -np.pi / 2       # nu + w at T0
        q = np.sqrt((1 - ec) / (1 + ec))
        E0 = 2 * np.arctan2(q * np.sin((th - om) / 2), np.cos((th - om) / 2))
        M = 2 * np.pi * (((t - T0) / P) % 1.0) + E0 - ec * np.sin(E0)
        M = np.mod(M + np.pi, 2 * np.pi) - np.pi
        E = M + 0.85 * np.sign(np.sin(M)) * ec
        for _ in range(40):
            E = E - (E - ec * np.sin(E) - M) / (1 - ec * np.cos(E))
        u = np.cos(2 * np.arctan2(np.sin(E / 2), q * np.cos(E / 2)) + om) + ec * np.cos(om)
        A = np.column_stack([np.ones_like(t), u]) / e[:, None]
        c, *_ = np.linalg.lstsq(A, v / e, rcond=None)
        return c, A @ c - v / e
    best = None
    for h0 in (-.5, -.2, 0, .2, .5):
        for k0 in (-.4, 0, .4):
            try:
                s = least_squares(lambda p: model(p)[1], (h0, k0), bounds=(-.67, .67))
            except (ValueError, np.linalg.LinAlgError):
                continue
            c = model(s.x)[0]
            if c[1] > 0 and (best is None or s.cost < best[0].cost):
                best = (s, c)
    if best is None or len(t) < 10:
        return None
    s, c = best
    c2r = 2 * s.cost / (len(t) - 4)
    # full Jacobian including gamma and K, by finite differences
    def full(p):
        h, k = p[:2]
        m = model((h, k))
        A = (m[1] + v / e - m[0][0] / e) / m[0][1]
        return p[2] / e + p[3] * A
    p0 = np.array([*s.x, *c])
    J = np.column_stack([(full(p0 + d) - full(p0 - d)) / (2 * np.abs(d).sum()) for d in np.diag([1e-4, 1e-4, 1e-3, 1e-3])])
    try:
        cov = np.linalg.inv(J.T @ J) * max(1, c2r)
    except np.linalg.LinAlgError:
        return None
    sd = np.sqrt(np.abs(np.diag(cov)))
    return dict(esinw=s.x[0], s_esinw=sd[0], ecosw=s.x[1], s_ecosw=sd[1], ecc=float(np.hypot(*s.x)), Kkep=c[1], sKkep=sd[3], chi2r_kep=c2r)


def main():
    data, _ = analyse.load(sys.argv[1:])
    w = json.load(open("results/gates.json"))["G2"]["scale"]
    ver = {(r["source_id"], r["P"]): r for r in csv.DictReader(open("results/verdicts.csv"))}
    rows = []
    for r, t, v, e, P, T0 in data:
        q = ver.get((r["source_id"], r["P"]))
        if q and q["verdict"] in ("STAR", "MIRROR_STAR"):
            k = kfit(t, v, e, P, T0, 1 if q["verdict"] == "STAR" else -1)
            if k:
                rows.append({**{a: q[a] for a in ("tic", "source_id", "toi", "toi_disp", "eum_tier", "verdict", "P", "S", "depth_ppm", "m2")},
                             **{a: float(f"{b:.4g}") for a, b in k.items()}})
    csv.DictWriter(open("results/eccentric.csv", "w"), rows[0].keys(), lineterminator="\n").writerows([dict(zip(rows[0], rows[0])), *rows])
    out = {}
    for k in ("MIRROR_STAR", "STAR"):
        s = [r for r in rows if r["verdict"] == k]
        g = [r for r in s if r["s_esinw"] < 0.1]
        sig = [r for r in g if abs(r["esinw"]) > 2 * r["s_esinw"]]
        out[k] = dict(fitted=len(s), measured=len(g), significant=len(sig), negative=sum(r["esinw"] < 0 for r in sig),
                      positive=sum(r["esinw"] > 0 for r in sig), median_ecc=float(np.median([r["ecc"] for r in g])),
                      median_esinw=float(np.median([r["esinw"] for r in g])))
        print(k, out[k])
    rng = np.random.default_rng(20261221)
    perm = rng.permutation(len(data))
    c, n = Counter(), 0
    for (r, t, v, e, P, T0), j in zip(data, perm):
        r2, *_, P2, T2 = data[j]
        if abs(P2 / P - 1) < 0.02 or r["source_id"] == r2["source_id"]:
            continue
        o = analyse.verdict({**r, "P": r2["P"]}, t, v, e, P2, T2, w)
        n += 1
        c[o["verdict"] if o else "none"] += 1
    out["swapped"] = dict(n=n, **c)
    print("swapped ephemerides:", n, dict(c))
    json.dump(out, open("results/secondary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
