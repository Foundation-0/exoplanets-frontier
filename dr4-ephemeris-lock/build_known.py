"""Known answers: stars transited by low-mass stars (EBLM IV, Triaud et al. 2017, arXiv:1707.07521), from the paper's LaTeX.
Usage: build_known.py EBLM.tex  -> results/known.csv (positions still to be matched to Gaia DR4)."""
import csv, re, sys
tex = open(sys.argv[1], errors="replace").read()
val = lambda s: float(re.sub(r"\(.*?\)", "", s).replace("$", "").replace("<", ""))


def err(s):
    m = re.search(r"([\d.]+)\(([\d.]+)\)", s)
    if not m:
        return None
    d = len(m[1].split(".")[1]) if "." in m[1] else 0
    return float(m[2]) if "." in m[2] else int(m[2]) * 10.0 ** -d


par = tex[tex.index(r"\label{tab:params}"):]
par = par[:par.index(r"\end{longtable}")]
obs = tex[tex.index(r"\label{tab:obs}"):]
obs = obs[:obs.index(r"\end{longtable}")]
o = {}
for l in obs.splitlines():
    c = [x.strip() for x in l.rstrip("\\ ").split("&")]
    if c[0].startswith("EBLM J") and len(c) >= 6:
        h, m, s = map(float, c[1].split())
        sg = -1 if c[2].startswith("-") else 1
        d, dm, ds = map(float, c[2].lstrip("+-").split())
        o[c[0]] = (15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600), float(c[4]) + 2455000)
rows = []
for l in par.splitlines():
    c = [x.strip() for x in l.rstrip("\\ ").split("&")]
    if c[0].startswith("EBLM J") and c[0] in o:
        lim = "<" in c[4]
        rows.append(dict(name=c[0], ra=round(o[c[0]][0], 6), dec=round(o[c[0]][1], 6), P=val(c[1]), eP=err(c[1]), T0=o[c[0]][2],
                         K=val(c[3]), ecc=0.0 if lim else val(c[4]), omega=0.0 if "--" in c[5] else val(c[5]),
                         m1=val(c[8]), m2=val(c[9])))
w = csv.DictWriter(open("results/known.csv", "w"), rows[0].keys(), lineterminator="\n")
w.writeheader()
w.writerows(rows)
print(len(rows), "systems;", rows[0])
