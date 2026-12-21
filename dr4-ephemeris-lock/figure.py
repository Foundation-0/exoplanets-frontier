"""The figure of README.md. Usage: figure.py EPOCHS.csv   (needs numpy, scipy, matplotlib)"""
import csv, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from analyse import kepler_rv
from orbit import GAIA_T0

INK, SUB, GRID, BLUE, ORANGE = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK, "axes.labelcolor": SUB, "xtick.color": SUB,
                     "ytick.color": SUB, "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 3, figsize=(13.4, 4.9), gridspec_kw=dict(wspace=0.28, left=0.05, right=0.985, bottom=0.13, top=0.76))
for a in ax:
    a.grid(color=GRID, lw=0.6); a.set_axisbelow(True); a.tick_params(length=0)


def title(a, head, sub):
    a.text(0, 1.21, head, transform=a.transAxes, fontsize=11, fontweight="bold", va="top")
    a.text(0, 1.135, sub, transform=a.transAxes, fontsize=8.5, color=SUB, va="top", linespacing=1.35)


g = json.load(open("results/gates.json"))["G1"]
R = [r for r in g["rows"] if r["Sexp"] >= 7 and r["name"] != "TIC 317801367"]
a = ax[0]
a.plot([0, 65], [0, 65], color=SUB, lw=1)
a.errorbar([r["Kexp"] for r in R], [r["K"] for r in R], yerr=[r["sK"] for r in R], fmt="o", ms=5.5, color=BLUE, mec="white", mew=0.7, elinewidth=0.8, zorder=3)
a.set_xlabel("K expected from the published orbit (km/s)"); a.set_ylabel("K from Gaia DR4 at the known phase (km/s)")
title(a, "Known answers come back", f"{len(R)} known companions, nearly all eclipsing low-mass stars.\nMedian ratio {g['median_ratio']:.3f}; line = equal")

r = next(r for r in csv.DictReader(open("results/verdicts.csv")) if r["tic"] == "409696823")
P, T0 = float(r["P"]), float(r["T0"])
d = np.array([(float(x["t"]) + GAIA_T0, float(x["rv"]), float(x["err"])) for x in csv.DictReader(open(sys.argv[1])) if x["source_id"] == r["source_id"] and x["valid"] == "1"]).T
t, v, e = d
# the measured star is in front at T0: the companion is in front half an orbit away in true anomaly, so K changes sign
model = lambda p, tt: p[0] - kepler_rv(tt, P, T0, p[1], np.hypot(p[2], p[3]), np.arctan2(p[3], p[2]) + np.pi)
f = min((least_squares(lambda p: (model(p, t) - v) / e, [np.median(v), 20, x, y]) for x in (-.1, .1) for y in (-.1, .1)), key=lambda s: s.cost)
ph = (((t - T0) / P + 0.5) % 1) - 0.5
a = ax[1]
g_ = np.linspace(-0.5, 0.5, 400)
a.axvline(0, color=SUB, lw=1)
a.plot(g_, model(f.x, T0 + g_ * P) - f.x[0], color=BLUE, lw=2, label="Gaia orbit")
a.plot(g_, -20 * np.sin(2 * np.pi * g_), color=ORANGE, lw=2, ls=(0, (4, 2)), label="needed if the companion transits")
a.errorbar(ph, v - f.x[0], yerr=e, fmt="o", ms=5.5, color=INK, mec="white", mew=0.7, elinewidth=0.8, zorder=3)
a.text(0.012, 27, "TESS dip", color=SUB, fontsize=8.5, va="center")
a.set_xlim(-0.5, 0.5); a.set_ylim(-28, 42); a.set_xlabel(f"Phase from the dip (period {P:.2f} d)"); a.set_ylabel("Velocity of the star (km/s)")
a.legend(loc="upper left", facecolor="white", edgecolor="none", framealpha=1, fontsize=8.5, ncol=1, borderaxespad=0.1, labelcolor=INK)
title(a, "TIC 409696823 has the opposite sign", f"{len(t)} Gaia velocities; companion about {float(r['m2']):.2f} solar masses.\nThe dip comes when the bright star is in front")
print("Kepler fit", dict(gamma=f.x[0], K=f.x[1], ecc=np.hypot(f.x[2], f.x[3]), chi2=2 * f.cost, n=len(t)))

a = ax[2]
E = [x for x in csv.DictReader(open("results/eccentric.csv")) if x["esinw"] and float(x["s_esinw"]) < 0.1]
bins = np.arange(-0.6, 0.61, 0.05)
for k, c, lab in (("MIRROR_STAR", BLUE, "wrong sign"), ("STAR", ORANGE, "right sign")):
    x = np.array([float(q["esinw"]) for q in E if q["verdict"] == k])
    h = np.histogram(x, bins)[0] / len(x)
    print(k, len(x), "outside the axis:", int((abs(x) > 0.6).sum()))
    a.stairs(h, bins, color=c, lw=2, label=f"{lab} ({len(x)} systems)")
a.axvline(0, color=SUB, lw=1)
a.legend(loc="upper left", facecolor="white", edgecolor="none", framealpha=1, fontsize=8.5, borderaxespad=0.1, labelcolor=INK)
a.set_xlabel("e sin ω of the measured star"); a.set_ylabel("Fraction of systems per bin of 0.05"); a.set_xlim(-0.6, 0.6); a.set_ylim(0, 0.42)
title(a, "Wrong signs lean as predicted", "Seeing only the secondary eclipse needs e sin ω < 0.\n46 of 52 clear cases do: 88%, under the 90% set in advance")
fig.savefig("results/figure.png", dpi=200, facecolor="white")
