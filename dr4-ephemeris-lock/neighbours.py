"""The neighbour test of PROTOCOL.md: is an eclipsing binary within 60 arcsec making the dips? Needs numpy.
results/dr4_ebs_near_targets.csv holds the rows of gaiadr4.vari_eclipsing_binary within about 105 arcsec of a target."""
import csv, json
from collections import defaultdict
import numpy as np

num = lambda x: float(x) if x not in ("", None) else float("nan")
GAIA_T0 = 2455197.5
ebs = list(csv.DictReader(open("results/dr4_ebs_near_targets.csv")))
E = {k: np.array([num(r[k]) for r in ebs]) for k in ebs[0] if k != "source_id"}
Eid = np.array([int(r["source_id"]) for r in ebs])
T = [r for r in csv.DictReader(open("results/targets.csv")) if r["source_id"] and num(r["T0"]) > 2.4e6]
gmag = np.array([num(r["phot_g_mean_mag"]) for r in T])


def pairs():
    out = []
    for i, r in enumerate(T):
        ra, dec = float(r["ra"]), float(r["dec"])
        dd = np.abs(E["dec"] - dec) < 60 / 3600
        sep = np.hypot((E["ra"][dd] - ra) * np.cos(np.radians(dec)), E["dec"][dd] - dec) * 3600
        out += [(i, j, s) for j, s in zip(np.flatnonzero(dd), sep) if s <= 60]
    return out


def match(i, j, P, T0, depth, need_flux=True):
    """Period ratio and phase offset if EB j can make the dips of ephemeris (P, T0) at target i, else None."""
    Pe = 1 / E["frequency"][j]
    for k in (0.5, 1.0, 2.0):                       # EB period / transit period
        if abs(Pe / (P * k) - 1) > 1e-3:
            continue
        best = None
        n = round((GAIA_T0 + 2700 - T0) / P)        # carry the transit to the middle of the Gaia data
        for m in range(n, n + (2 if k == 2.0 else 1)):
            for ph, dm in ((E["derived_primary_ecl_phase"][j], E["derived_primary_ecl_depth"][j]),
                           (E["derived_secondary_ecl_phase"][j], E["derived_secondary_ecl_depth"][j])):
                if not np.isfinite(ph) or not np.isfinite(dm):
                    continue
                d = ((T0 + m * P - GAIA_T0 - E["reference_time"][j]) / Pe - ph + 0.5) % 1 - 0.5
                fr = 10 ** (-0.4 * (E["gmag"][j] - gmag[i]))
                light = fr * (1 - 10 ** (-0.4 * dm))
                if abs(d) <= 0.05 and (not need_flux or light >= 0.3 * depth * 1e-6) and (best is None or abs(d) < abs(best[1])):
                    best = (k, float(d), float(fr), float(light))
        if best:
            return best
    return None


pr = pairs()
off = [p for p in pr if Eid[p[1]] != int(T[p[0]]["source_id"])]
on = [p for p in pr if Eid[p[1]] == int(T[p[0]]["source_id"])]
eph = [(float(r["P"]), float(r["T0"]), num(r["depth_ppm"])) for r in T]
rows = []
for tag, L in (("neighbour", off), ("target", on)):
    for i, j, s in L:
        P, T0, dep = eph[i]
        b = match(i, j, P, T0, dep, tag == "neighbour")
        if b:
            r = T[i]
            rows.append(dict(kind=tag, tic=r["tic"], conf=r["conf"], toi=r["toi"], toi_disp=r["toi_disp"], eum_tier=r["eum_tier"], c08_class=r["c08_class"],
                             P=r["P"], depth_ppm=r["depth_ppm"], eb_source_id=int(Eid[j]), sep_arcsec=round(s, 2), eb_period=round(1 / E["frequency"][j], 7), ratio=b[0],
                             phase_offset=round(b[1], 4), flux_ratio=float(f"{b[2]:.3g}"), depth_it_can_make_ppm=round(b[3] * 1e6)))
rng = np.random.default_rng(1)
null = []
for _ in range(100):
    q = rng.permutation(len(T))
    null.append(sum(match(i, j, *eph[q[i]]) is not None for i, j, s in off))
rows.sort(key=lambda r: (r["kind"], r["toi_disp"], r["sep_arcsec"]))
w = csv.DictWriter(open("results/neighbours.csv", "w"), rows[0].keys(), lineterminator="\n")
w.writeheader(); w.writerows(rows)
nb = [r for r in rows if r["kind"] == "neighbour"]
c = defaultdict(int)
for r in nb:
    c["confirmed planet" if r["conf"] else "TOI " + r["toi_disp"] if r["toi"] else "eumemic " + r["eum_tier"]] += 1
res = dict(targets=len(T), eb_target_pairs=len(off), matches=len(nb), chance_mean=float(np.mean(null)), chance_max=int(max(null)), on_target=len(rows) - len(nb), by_label=dict(c))
json.dump(res, open("results/neighbours.json", "w"), indent=1)
print(res)
if __name__ == "__main__":
    for r in nb:
        if not r["toi_disp"] in ("FP", "FA") and "FP" not in r["eum_tier"]:
            print(*[f"{k}={r[k]}" for k in ("tic", "conf", "toi", "toi_disp", "eum_tier", "c08_class", "P", "ratio", "phase_offset", "sep_arcsec", "flux_ratio", "depth_ppm", "depth_it_can_make_ppm")])
