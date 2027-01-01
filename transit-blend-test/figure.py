"""Draws results/figure.png from the same run as analyse.py."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analyse import run
from model import trapezoid

INK, GREY, COL = "#191919", "#666666", {"candidate": "#257de0", "planet": "#f47230", "blend": "#00b894"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#c8c8c8", "axes.labelcolor": GREY, "xtick.color": GREY, "ytick.color": GREY,
                     "axes.spines.top": False, "axes.spines.right": False, "text.color": INK})


def main():
    R = json.load(open("results/results.json"))
    _, evs = run("candidate")
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.9), layout="constrained")

    a = ax[0]                                                                       # 1. where the light goes missing
    th = np.linspace(0, 2 * np.pi, 200)
    for k in COL:
        o = R[k]["offset"]
        for s, al in ((3, .10), (1, .30)):
            a.fill(o["east_arcsec"] + s * o["err_east"] * np.cos(th), o["north_arcsec"] + s * o["err_north"] * np.sin(th), color=COL[k], alpha=al, lw=0)
        a.plot(o["east_arcsec"], o["north_arcsec"], "o", ms=8, color=COL[k], mec="white", mew=1.5)
    a.text(4.0, -2.6, "TIC 224279805", ha="center"), a.text(-4.1, -2.6, "TOI-4994 b\n(planet)", ha="center", va="top"), a.text(-4.3, 5.0, "TOI-4053.01\n(known blend)", ha="left", va="center")
    a.plot(0, 0, "+", ms=15, mew=2, color=INK)
    a.annotate("the star the dip\nis listed under", (0.3, 0.3), (4.2, 3.0), ha="left", color=GREY, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8))
    a.plot(-0.32, 5.83, "x", ms=10, mew=2, color=INK)
    a.annotate("eclipsing star named\nby ExoFOP (blend only)", (-0.25, 6.2), (6.5, 9.4), ha="left", color=GREY, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8))
    a.set(xlim=(9, -10), ylim=(-6, 11), xlabel="East of the star (arcsec)", ylabel="North of the star (arcsec)", aspect="equal")
    a.set_title("The lost light comes from TIC 224279805\n1 and 3 sigma; its nearest bright-enough neighbour is at 46 arcsec", loc="left", fontsize=10)

    a = ax[1]                                                                       # 2. the five dips
    sh = R["candidate"]["shape"]
    for i, e in enumerate(evs):
        h = e["h"] - (e["tc"] - e["t_ref"]) * 24
        y = e["lc1"] / np.polyval(np.polyfit(h[np.abs(h) > 3.6], e["lc1"][np.abs(h) > 3.6], 1), h)
        b = np.arange(-9, 9.01, 0.5)
        ix = np.digitize(h, b)
        q = [j for j in range(1, len(b)) if (ix == j).any()]
        x, v = np.array([h[ix == j].mean() for j in q]), np.array([y[ix == j].mean() for j in q])
        g = np.linspace(-9, 9, 400)
        a.plot(g, 1e3 * (1 - e["d_lc1"] * 1e-6 * trapezoid(g, sh["width_h"], sh["width_h"] * sh["ingress_frac"], e["exp_h"])) - 1000 - 11 * i, color="#9dc8f7", lw=2)
        a.plot(x, 1e3 * v - 1000 - 11 * i, "o", ms=4, color=COL["candidate"])
        a.text(9.3, -11 * i, f"S{e['sector']}", va="center", color=GREY)
    a.set(xlim=(-9.5, 11), xlabel="Hours from mid-dip", ylabel="Brightness change (parts per thousand, shifted)")
    a.set_title("Five dips, 2018 to 2026, same depth and shape\nhalf-hour means and the shared fit", loc="left", fontsize=10)

    a = ax[2]                                                                       # 3. timing
    from model import Ephemeris
    E = Ephemeris([e["cycle"] for e in evs], [e["tc"] for e in evs], [e["tc_err"] for e in evs])
    n = np.arange(-4, 160)
    t, s = E(n)
    yr = 2000 + (t + 2457000 - 2451545) / 365.25
    a.fill_between(yr, -1440 * s, 1440 * s, color="#cce3fd", lw=0)
    a.axhline(0, color="#9dc8f7", lw=2)
    for e in evs:
        i = e["cycle"] + 4
        a.errorbar(yr[i], 1440 * (e["tc"] - t[i]), 1440 * e["tc_err"], fmt="o", ms=7, color=COL["candidate"], mec="white", lw=2)
        a.annotate(f"S{e['sector']}", (yr[i], 1440 * (e["tc"] - t[i])), xytext=(-8, 0) if e["sector"] == 103 else (8, 0), textcoords="offset points",
                   va="center", ha="right" if e["sector"] == 103 else "left", color=GREY)
    i = 124 + 4
    a.plot(yr[i], 0, "x", ms=9, mew=2, color=INK)
    a.annotate("S105: star lost in\nscattered light", (yr[i], -.4), (2025.2, -12.5), ha="center", color=GREY, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8))
    i = 144 + 4
    a.plot(yr[i], 0, "D", ms=8, color="white", mec=COL["candidate"], mew=2)
    a.annotate("30 Sep 2027\n±%.1f min" % (1440 * s[i]), (yr[i], .6), (2027.3, 9), ha="center", color=GREY, arrowprops=dict(arrowstyle="-", color=GREY, lw=.8))
    a.set(ylim=(-16, 16), xlabel="Year", ylabel="Minutes late (+) or early (-)")
    a.set_title("A fixed period of %.5f days fits all five\nshaded: 1 sigma of the prediction" % E.p, loc="left", fontsize=10)
    fig.savefig("results/figure.png", dpi=130)


if __name__ == "__main__":
    main()
