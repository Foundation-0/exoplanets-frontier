"""Does the companion mass from Gaia predict the depth of the dip? Usage: depth.py inputs/dwarf_table.txt   (needs numpy)
Added after the verdicts were seen, so it is a consistency check and not a registered test.
Star in front (K > 0): depth = (R2/R1)^2. Star behind (K < 0): the dip is the companion's light vanishing, depth = L2/(L1+L2) in the TESS band.
R2 and L2 come from m2 through the Pecaut & Mamajek dwarf table (M_T taken as M_Ic = Mv - (V-Ic)); L1 from Tmag and the DR4 parallax. Extinction ignored.
Both formulas are for a full, central eclipse, so a grazing one may be shallower and nothing should be much deeper."""
import csv, json, sys
import numpy as np
rows, ix = [], {}
for line in open(sys.argv[1]):
    f = line.split()
    if line.startswith("#SpT") and not rows:
        ix = {k: f.index(k) for k in ("Mv", "V-Ic", "R_Rsun", "Msun")}
    elif ix and len(f) > max(ix.values()) and f[0].endswith("V") and not line.startswith("#"):
        try:
            rows.append([float(f[ix[k]]) for k in ("Msun", "Mv", "V-Ic", "R_Rsun")])
        except ValueError:
            pass
t = np.array(sorted(r for r in rows if r[0] < 2))
MT = lambda m: np.interp(m, t[:, 0], t[:, 1] - t[:, 2])
R = lambda m: np.interp(m, t[:, 0], t[:, 3])
num = lambda x: float(x) if x not in ("", None) else float("nan")
T = {(r["tic"], r["P"]): r for r in csv.DictReader(open("results/targets.csv"))}
out = []
for r in csv.DictReader(open("results/verdicts.csv")):
    if r["verdict"] not in ("STAR", "MIRROR_STAR"):
        continue
    q = T[r["tic"], r["P"]]
    m2, plx, d = num(r["m2"]), num(q["parallax"]), num(r["depth_ppm"]) * 1e-6
    if not (m2 >= t[0, 0] and plx > 0 and d > 0):
        continue
    f = 10 ** (-0.4 * (MT(m2) - (num(q["Tmag"]) + 5 * np.log10(plx / 100))))
    out.append(dict(tic=r["tic"], toi=r["toi"], verdict=r["verdict"], m2=m2, depth_ppm=round(d * 1e6), if_behind_ppm=round(1e6 * f / (1 + f)), if_in_front_ppm=round(1e6 * (R(m2) / num(q["rstar"])) ** 2) if num(q["rstar"]) > 0 else ""))
w = csv.DictWriter(open("results/depth.csv", "w"), out[0].keys(), lineterminator="\n")
w.writeheader(); w.writerows(out)
res = {"table_mass_range": [t[0, 0], t[-1, 0]]}
for v in ("MIRROR_STAR", "STAR"):
    s = [r for r in out if r["verdict"] == v]
    for k in ("if_behind_ppm", "if_in_front_ppm"):
        x = np.array([(np.log10(r["depth_ppm"]), np.log10(r[k])) for r in s if r[k]])
        z = x[:, 0] - x[:, 1]
        rk = lambda a: np.argsort(np.argsort(a))
        res[f"{v} {k}"] = dict(n=len(z), median_observed_over_predicted=round(float(10 ** np.median(z)), 3), scatter_dex=round(float(np.percentile(z, 84) - np.percentile(z, 16)) / 2, 3),
                               rank_correlation=round(float(np.corrcoef(rk(x[:, 0]), rk(x[:, 1]))[0, 1]), 3), deeper_than_1p5x_predicted=int((z > np.log10(1.5)).sum()))
json.dump(res, open("results/depth.json", "w"), indent=1)
print(json.dumps(res, indent=1))
