"""Two reports from the results files. Usage: compare.py NSS.csv PLATINUM_AND_GOLD.csv
1. our K and e sin w against the orbits DR4 itself publishes (gaiadr4.nss_two_body_orbit); 2. the repository's C-08 follow-up list."""
import csv, json, math, statistics as st, sys
from collections import Counter, defaultdict
V = list(csv.DictReader(open("results/verdicts.csv")))
nss = defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):
    if "SB1" in r["solution_type"] and r["period"] and r["semi_amplitude_primary"]:
        nss[r["source_id"]].append(r)
ratio, w = [], defaultdict(list)
for r in V:
    if r["verdict"] not in ("STAR", "MIRROR_STAR", "STRADDLES", "SUBSTELLAR"):
        continue
    for n in nss[r["source_id"]]:
        if abs(float(n["period"]) / float(r["P"]) - 1) < 0.01:
            ratio.append(abs(float(r["K"])) / float(n["semi_amplitude_primary"]))
            if n["eccentricity"] and n["arg_periastron"]:
                e = float(n["eccentricity"])
                w[r["verdict"]].append((e, e * math.sin(math.radians(float(n["arg_periastron"])))))
            break
q = st.quantiles(ratio, n=100)
out = {"orbits_shared_with_DR4": len(ratio), "K_ratio_median": round(st.median(ratio), 3), "K_ratio_16_84": [round(q[15], 3), round(q[83], 3)]}
for k in ("STAR", "MIRROR_STAR"):
    x = [b for a, b in w[k] if a > 0.05]
    out[f"DR4_esinw_{k}"] = {"with_orbit": len(w[k]), "e_above_0.05": len(x), "negative": sum(b < 0 for b in x)}
tics = {r["tic_id"] if "tic_id" in r else r["tic"]: r for r in csv.DictReader(open(sys.argv[2]))}
hit = [r for r in V if r["c08_class"]]
out["C08"] = {"listed": len(tics), "tested": len(hit), "verdicts": dict(Counter(r["verdict"] for r in hit)),
              "fail": [dict(tic=r["tic"], c08=r["c08_class"], verdict=r["verdict"], P=float(r["P"]), K=float(r["K"]), S=float(r["S"]), m2=r["m2"]) for r in hit if "STAR" in r["verdict"] and r["verdict"] != "NO_STAR" or r["verdict"] == "NOT_LOCKED"]}
json.dump(out, open("results/compare.json", "w"), indent=1)
print(json.dumps(out, indent=1))
