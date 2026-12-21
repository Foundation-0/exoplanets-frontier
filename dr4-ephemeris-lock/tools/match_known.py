"""Second half of build_known.py: add TIC and Gaia DR4 numbers to results/known.csv, and TIC 317801367. Usage: match_known.py INPUT_DIR
Uses INPUT_DIR/known_tic.json (brightest TIC star within 0.004 deg, from MAST), tap/xk.csv (queries/dr2_to_dr4.adql for
those stars) and tap/k317.csv (queries/tic317801367.adql)."""
import csv, json, math, sys
D, K = sys.argv[1], "results/known.csv"
tic = {r[0]: r for r in json.load(open(f"{D}/known_tic.json"))}
f = lambda r, k: abs(float(r[k])) if r[k] else 1
best = {}
for r in csv.DictReader(open(f"{D}/tap/xk.csv")):
    s = f(r, "d23") * .01 + f(r, "d34") * .01 + 2 * f(r, "m23") + 2 * f(r, "m34")
    if r["dr2"] not in best or s < best[r["dr2"]][0]:
        best[r["dr2"]] = (s, r)
G = ("source_id", "external_apparent_grvs", "phot_g_mean_mag", "rv_assumed_sb2")
out = []
for r in csv.DictReader(open(K)):
    if r["name"] not in tic:
        continue
    r = {k: r[k] for k in ("name", "ra", "dec", "P", "eP", "T0", "K", "ecc", "omega", "m1", "m2")}
    t = tic[r["name"]]
    g = best.get(t[2], (0, {}))[1]
    r["tic"] = t[1]
    r["phase_err"] = round(math.hypot(.003, (2457900 - float(r["T0"])) / float(r["P"]) * float(r["eP"])) / float(r["P"]), 5)
    r.update({k: g.get(k, "") for k in G}, ref="arXiv:1707.07521")
    out.append(r)
g = next(csv.DictReader(open(f"{D}/tap/k317.csv")))
out.append(dict(name="TIC 317801367", ra=g["ra"], dec=g["dec"], P=11.6245058, eP=1.14e-5, T0=2458475.81296, K=7.86, ecc=0, omega=0, m1="", m2=0.102,
                tic=317801367, phase_err=0.0003, source_id=g["source_id"], external_apparent_grvs=g["external_apparent_grvs"],
                phot_g_mean_mag=g["phot_g_mean_mag"], rv_assumed_sb2="", ref="arXiv:2612.18653"))
w = csv.DictWriter(open(K, "w"), out[0].keys(), lineterminator="\n")
w.writeheader(); w.writerows(out)
print(len(out), "known,", sum(r["source_id"] != "" for r in out), "matched")
