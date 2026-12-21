"""Apply PROTOCOL.md. Usage: analyse.py gates|all EPOCHS.csv

`gates` prints the three gates and writes results/gates.json. `all` refuses to run unless they passed.
"""
import csv, json, sys, zlib
from collections import Counter, defaultdict
import numpy as np
import orbit

num = lambda x: float(x) if x not in ("", None) else None


def load(epochs):
    d = defaultdict(list)
    for r in csv.DictReader(open(epochs)):
        if r["valid"] == "1":
            d[r["source_id"]].append((float(r["t"]), float(r["rv"]), float(r["err"])))
    d = {k: np.array(v).T for k, v in d.items() if len(v) >= 8}
    out = []
    for r in csv.DictReader(open("results/targets.csv")):
        if r["source_id"] in d and num(r["phase_err"]) is not None and num(r["phase_err"]) <= 0.1:
            t, v, e = d[r["source_id"]]
            out.append((r, t + orbit.GAIA_T0, v, e, float(r["P"]), float(r["T0"])))
    return out


def robust(x):
    x = np.asarray(x)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def gates(data):
    big, small, one = [], [], None
    for r, t, v, e, P, T0 in data:
        f = orbit.fit(t, v, e, P, T0)
        if f is None:
            continue
        if r["tic"] == "317801367":
            one = dict(name=r["conf"] or r["toi"], P=P, K=f["K"], sK=f["sK"], S=f["S"], n=f["n"])
        kp = num(r["Kpub"])
        if not r["conf"] or kp is None or kp <= 0 or r["controversial"] == "1":
            continue
        kp /= 1000.0
        if kp / f["sK"] >= 7:
            big.append((r["conf"], kp, f["K"], f["sK"], f["S"], f["C"]))
        if kp < 0.3 and num(r["eKpub"]):
            small.append((f["S"] - kp / f["sK"], f["SC"], f["sK"], r["conf"]))
    S, SC = np.array([s[0] for s in small]), np.array([s[1] for s in small])
    w = max(1.0, robust(S), robust(SC))
    k, m, s = (np.array([b[i] for b in big]) for i in (1, 2, 3))
    wt = (k / s) ** 2
    ratio, eratio = float(np.sum(wt * m / k) / wt.sum()), float(w / np.sqrt(wt.sum()))
    rec = float(np.mean([b[4] / w >= 5 for b in big]))
    g = dict(
        G1=dict(n=len(big), recovered=rec, ratio=ratio, ratio_err=eratio, passed=bool(rec >= 0.8 and abs(ratio - 1) <= 0.1),
                rows=[dict(zip(("name", "Kpub", "K", "sK", "S", "C"), b)) for b in sorted(big, key=lambda b: -b[4])]),
        G2=dict(n=len(small), mean_S=float(S.mean()), mean_C=float(SC.mean()), scatter_S=robust(S), scatter_C=robust(SC), std_S=float(S.std()),
                std_C=float(SC.std()), beyond5_S=int(np.sum(abs(S) >= 5)), beyond5_C=int(np.sum(abs(SC) >= 5)), median_sK=float(np.median([s[2] for s in small])),
                scale=w, passed=bool(abs(S.mean()) <= 0.15), extreme=[(s[3], s[0]) for s in small if abs(s[0]) >= 5]),
        G3=dict(star=one, passed=bool(one and abs(one["K"] - 7.86) <= 2 * float(np.hypot(one["sK"] * w, 1.32)))))
    return g


def verdict(r, t, v, e, P, T0, w):
    rng = np.random.default_rng(zlib.crc32(f"{r['source_id']}{P}".encode()))
    f, sg = orbit.detection(t, v, e, P, T0, rng, w)
    if f is None:
        return None
    M1 = num(r["mstar"])
    o = dict(n=f["n"], K=f["K"], sK=f["sK"], S=f["S"], C=f["C"], sC=f["sC"], loo=f.get("loo"), wrong=f.get("wrong"),
             dchi2=f["dchi2"], chi2r=f["chi2r"])
    f2, sg2 = orbit.detection(t, v, e, 2 * P, T0, rng, w, True)
    if f2:
        o.update(K2P=f2["K"], sK2P=f2["sK"], S2P=f2["S"], C2P=f2["C"])
    if M1:
        o["m2"] = orbit.mass(abs(f["K"]), P, M1)
        o["m2_lo"] = orbit.mass(abs(f["K"]) - 2 * f["sK"], P, M1)
        o["m2_hi"] = orbit.mass(abs(f["K"]) + 2 * f["sK"], P, M1)
        o["m2_max3"] = orbit.mass(max(f["K"], 0) + 3 * f["sK"], P, M1)
    if sg:
        k = "NO_HOST_MASS" if not M1 else "STAR" if o["m2_lo"] > 0.075 else "SUBSTELLAR" if o["m2_hi"] < 0.075 else "STRADDLES"
        o["verdict"] = k if sg > 0 else "MIRROR_" + k
    elif sg2:
        o["verdict"] = "BINARY_2P"
        if M1:
            o["m2"] = orbit.mass(abs(f2["K"]), 2 * P, M1)
    elif f["dchi2"] > 30:
        o["verdict"] = "NOT_LOCKED"
    elif not M1:
        o["verdict"] = "NO_HOST_MASS"
    else:
        o["verdict"] = "PLANET_MASS" if o["m2_max3"] < 13 * orbit.MJ else "NO_STAR" if o["m2_max3"] < 0.075 else "UNINFORMATIVE"
    return o


def group(r):
    if r["conf"]:
        return "confirmed planet"
    if r["toi"]:
        return "TOI " + {"PC": "candidate", "APC": "ambiguous", "FP": "false positive", "FA": "false alarm",
                         "CP": "confirmed", "KP": "known"}.get(r["toi_disp"], "unlabelled")
    return "eumemic only"


def main():
    data = load(sys.argv[2])
    if sys.argv[1] == "gates":
        g = gates(data)
        json.dump(g, open("results/gates.json", "w"), indent=1)
        print("targets with 8+ valid velocities and a known phase:", len(data))
        for k in ("G1", "G2", "G3"):
            print(k, {a: b for a, b in g[k].items() if a != "rows"})
        for b in g["G1"]["rows"]:
            print(f"  {b['name']:24s} published {b['Kpub']:7.3f}  Gaia {b['K']:7.3f} +/- {b['sK']:.3f}  S {b['S']:6.1f}")
        return
    g = json.load(open("results/gates.json"))
    assert_ok = all(g[k]["passed"] for k in ("G1", "G2", "G3"))
    if not assert_ok:
        sys.exit("A gate failed. PROTOCOL.md allows no candidate verdicts.")
    rows, tab = [], defaultdict(Counter)
    for x in data:
        o = verdict(*x, g["G2"]["scale"])
        if o:
            rows.append({**{k: x[0][k] for k in ("tic", "source_id", "conf", "toi", "toi_disp", "eum_tier", "c08_class", "P", "T0", "phase_err",
                     "depth_ppm", "rade", "mstar", "Tmag", "Kpub", "controversial", "ruwe")}, "group": group(x[0]),
                     **{k: (f"{y:.5g}" if isinstance(y, float) else y) for k, y in o.items()}})
            tab[group(x[0])][o["verdict"]] += 1
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open("results/verdicts.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, keys, lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)
    vs = sorted({v for c in tab.values() for v in c})
    json.dump({k: dict(v) for k, v in tab.items()}, open("results/summary.json", "w"), indent=1, sort_keys=True)
    print(" " * 20, *(f"{v[:14]:>15s}" for v in vs))
    for k in sorted(tab):
        print(f"{k:20s}", *(f"{tab[k][v]:15d}" for v in vs))


if __name__ == "__main__":
    main()
