"""Merge the three samples into one target list with one ephemeris each. Usage: build_targets.py INPUT_DIR EUMEMIC_DIR"""
import csv, glob, math, sys
from collections import defaultdict

IN, EUM = sys.argv[1], sys.argv[2]
MID = 2457900.0                       # middle of the Gaia DR4 span, BJD


def num(x):
    try:
        y = float(x)
        return y if math.isfinite(y) else None
    except (TypeError, ValueError):
        return None


def sphase(P, eP, T0, eT0):
    if not P or P <= 0 or not T0 or T0 < 2.4e6 or eP is None or eP <= 0:
        return None
    return math.hypot(eT0 if eT0 and eT0 > 0 else 0.007, (MID - T0) / P * eP) / P


cand = defaultdict(list)              # tic -> list of ephemeris rows


def add(tic, src, name, label, P, eP, T0, eT0, **kw):
    if P and P > 0:
        cand[tic].append(dict(src=src, name=name, label=label, P=P, T0=T0, sph=sphase(P, eP, T0, eT0), **kw))


tic = {int(r["ID"]): r for r in csv.DictReader(open(f"{IN}/tic.csv"))}
for r in csv.DictReader(open(f"{IN}/toi.csv")):
    add(int(r["tid"]), "TOI", "TOI-" + r["toi"], r["tfopwg_disp"], num(r["pl_orbper"]), num(r["pl_orbpererr1"]),
        num(r["pl_tranmid"]), num(r["pl_tranmiderr1"]), depth=num(r["pl_trandep"]), rade=num(r["pl_rade"]))

best = {}
for r in csv.DictReader(open(f"{IN}/ps.csv")):
    P, eP, T0, eT0 = (num(r[k]) for k in ("pl_orbper", "pl_orbpererr1", "pl_tranmid", "pl_tranmiderr1"))
    s = sphase(P, eP, T0, eT0)
    if s is not None and eT0 and (r["pl_name"] not in best or s < best[r["pl_name"]][0]):
        best[r["pl_name"]] = (s, P, eP, T0, eT0)
conf = {}
for r in csv.DictReader(open(f"{IN}/pscp.csv")):
    t = int(r["tic_id"][4:].split()[0]) if r["tic_id"].startswith("TIC ") else None
    if t is None:
        continue
    b = best.get(r["pl_name"])
    P, eP, T0, eT0 = b[1:] if b else (num(r["pl_orbper"]), None, None, None)
    rj = num(r["pl_radj"])
    add(t, "CONF", r["pl_name"], "controversial" if r["pl_controv_flag"] == "1" else "confirmed", P, eP, T0, eT0,
        Kpub=num(r["pl_rvamp"]), eKpub=num(r["pl_rvamperr1"]), massprov=r["pl_bmassprov"], mpub=num(r["pl_bmassj"]),
        rade=rj * 11.209 if rj else None, mstar=num(r["st_mass"]), ecc=num(r["pl_orbeccen"]),
        dr3=r["gaia_dr3_id"].split()[-1] if r["gaia_dr3_id"].strip() else None)
seen = set()
files = [f"{EUM}/results_public/candidates_allsky.csv"]
files += sorted(set(glob.glob(f"{EUM}/results_public/candidates*.csv")) - set(files))
for f in files:
    for r in csv.DictReader(open(f)):
        t, P = int(float(r["TIC"])), num(r["P_d"])
        if P is None or (t, round(P, 3)) in seen:
            continue
        seen.add((t, round(P, 3)))
        add(t, "EUM", f"TIC {t} P={P:.4f}", r.get("tier", ""), P, num(r.get("P_err")), num(r["T0_BJD"]), None,
            depth=num(r["depth_ppm"]), rade=num(r["Rp_Re"]))

score = lambda r, ks: sum((abs(float(r[k])) if r[k] else 1) * w for k, w in ks)
x2, x3 = {}, {}
for r in csv.DictReader(open(f"{IN}/tap/x2.csv")):
    s = score(r, (("d23", .01), ("d34", .01), ("m23", 2), ("m34", 2)))
    if r["dr2"] not in x2 or s < x2[r["dr2"]][0]:
        x2[r["dr2"]] = (s, r)
for r in csv.DictReader(open(f"{IN}/tap/x3.csv")):
    s = score(r, (("d34", .01), ("m34", 2)))
    if r["dr3"] not in x3 or s < x3[r["dr3"]][0]:
        x3[r["dr3"]] = (s, r)

plat = {}
for r in csv.DictReader(open("../results/platinum_followup_targets.csv")):
    plat[int(r["tic"]), round(float(r["P_d"]), 3)] = r["dr4_class"]

out = []
for t, rows in sorted(cand.items()):
    groups = []
    for r in rows:
        for g in groups:
            if abs(g[0]["P"] / r["P"] - 1) < 1e-3:
                g.append(r)
                break
        else:
            groups.append([r])
    for g in groups:
        e = min(g, key=lambda r: 9 if r["sph"] is None else r["sph"])
        by = {}
        for r in g:
            by.setdefault(r["src"], r)
        c = by.get("CONF", {})
        first = lambda k: next((r[k] for r in (by.get("TOI"), by.get("EUM"), c) if r and r.get(k) is not None), None)
        T = tic.get(t, {})
        s = (x3.get(c.get("dr3")) or x2.get(T.get("GAIA")) or (None, None))[1]
        m = c.get("mstar") or num(T.get("mass"))
        cl = next((v for (tt, p), v in plat.items() if tt == t and abs(p / e["P"] - 1) < 1e-3), "")
        out.append(dict(
            tic=t, conf=c.get("name", ""), toi=by.get("TOI", {}).get("name", ""), toi_disp=by.get("TOI", {}).get("label", ""),
            eum_tier=(by["EUM"]["label"] or "none") if "EUM" in by else "", c08_class=cl, P=e["P"], T0=e["T0"],
            phase_err=None if e["sph"] is None else round(e["sph"], 5), depth_ppm=first("depth"), rade=first("rade"),
            mstar=m, Tmag=num(T.get("Tmag")), rstar=num(T.get("rad")), Kpub=c.get("Kpub"), eKpub=c.get("eKpub"), massprov=c.get("massprov"), ecc=c.get("ecc"),
            controversial=int(c.get("label") == "controversial"),
            **{k: (s[k] if s else "") for k in ("source_id", "ra", "dec", "phot_g_mean_mag", "external_apparent_grvs",
               "radial_velocity", "radial_velocity_error", "rv_assumed_sb2", "ruwe", "parallax")}))
w = csv.DictWriter(open("results/targets.csv", "w"), fieldnames=out[0].keys(), lineterminator="\n")
w.writeheader()
w.writerows(out)
g = lambda f: sum(map(f, out))
print("targets", len(out), "stars", len({r["tic"] for r in out}), "| in CONF", g(lambda r: r["conf"] != ""),
      "TOI", g(lambda r: r["toi"] != ""), "EUM", g(lambda r: r["eum_tier"] != ""), "C-08 list", g(lambda r: r["c08_class"] != ""))
ok = [r for r in out if r["source_id"] and num(r["external_apparent_grvs"]) and float(r["external_apparent_grvs"]) <= 14]
print("no DR4 match", g(lambda r: not r["source_id"]), "| bright enough", len(ok), "stars", len({r["source_id"] for r in ok}),
      "| and phase known", sum(r["phase_err"] is not None and r["phase_err"] <= 0.1 for r in ok))
