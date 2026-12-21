"""What was already known about the stellar verdicts. Usage: novelty.py EXOFOP.csv NSS.csv -> results/stellar.csv"""
import csv, re, sys
from collections import Counter, defaultdict
ex = {f"TOI-{r['TOI']}": r for r in csv.DictReader(open(sys.argv[1]))}
nss = defaultdict(list)
for r in csv.DictReader(open(sys.argv[2])):
    if r["period"]:
        nss[r["source_id"]].append(r)
ecc = {(r["source_id"], r["P"]): r for r in csv.DictReader(open("results/eccentric.csv"))}
# Words that show somebody already suspected a stellar companion or an eclipsing binary;
# deliberately generous, so that "large", "offset" and "could be half" count as doubt
KNOWN = re.compile(r"\bS?EBs?\b|SB[12]|\bNEB|BEB|eclips|binar|stellar|\bRVs? (var|rul|show)|km/s|secondary|odd.?even|FP\b|false|retire|\bBD\b|M dwarf comp|V-?shape|blend|EBLM|NSS|\blarge\b|too big|is big|offset|be half|asymmetr", re.I)
out = []
for r in csv.DictReader(open("results/verdicts.csv")):
    if not re.search("STAR$|STRADDLES|BINARY_2P|MIRROR", r["verdict"]) or r["verdict"] == "NO_STAR":
        continue
    x = ex.get(r["toi"], {})
    note = (x.get("Comments") or "").strip()
    P = float(r["P"])
    m = [n for n in nss[r["source_id"]] if any(abs(float(n["period"]) / (P * k) - 1) < 0.01 for k in (.5, 1, 2))]
    e = ecc.get((r["source_id"], r["P"]), {})
    known = r["toi_disp"] in ("FP", "FA") or bool(KNOWN.search(note)) or "EB" in r["eum_tier"] or "FP" in r["eum_tier"]
    out.append(dict(tic=r["tic"], source_id=r["source_id"], toi=r["toi"], toi_disp=r["toi_disp"], eum_tier=r["eum_tier"], c08_class=r["c08_class"],
                    verdict=r["verdict"], P=r["P"], depth_ppm=r["depth_ppm"], rade=r["rade"], n=r["n"], K=r["K"], sK=r["sK"], S=r["S"], m2=r["m2"],
                    esinw=e.get("esinw", ""), s_esinw=e.get("s_esinw", ""), ecc=e.get("ecc", ""), dr4_orbit="; ".join(f"{n['solution_type']} P={float(n['period']):.5g} K={n['semi_amplitude_primary'][:6]}" for n in m),
                    already_doubted=int(known), exofop_note=note[:200]))
out.sort(key=lambda r: (r["already_doubted"], -abs(float(r["S"]))))
w = csv.DictWriter(open("results/stellar.csv", "w"), out[0].keys(), lineterminator="\n")
w.writeheader(); w.writerows(out)
c = Counter((r["verdict"], r["toi_disp"] or "eumemic " + r["eum_tier"], "doubted" if r["already_doubted"] else "NOT doubted", "DR4 orbit at P" if r["dr4_orbit"] else "no DR4 orbit") for r in out)
for k in sorted(c): print(c[k], *k)
