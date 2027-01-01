"""Next dips of TIC 224279805 with propagated errors, where they can be seen from, and what each remaining hypothesis predicts.
Reads results/results.json. Writes results/windows.csv, results/unresolved_star.csv and results/velocity_times.csv."""
import csv
import json
import math
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers

from fetch import roemer
from targets import TARGETS

iers.conf.auto_download, iers.conf.auto_max_age, iers.conf.iers_degraded_accuracy = False, None, "ignore"
warnings.filterwarnings("ignore")
SITES = {"Paranal": (-24.615, -70.39, 2400), "Sutherland": (-32.376, 20.811, 1800), "Siding Spring": (-31.273, 149.064, 1165)}
# Main-sequence stars: mass, radius, Teff (Pecaut & Mamajek 2013 and its online table, rounded)
DWARFS = [("G8V", 0.94, 0.914, 5480), ("K0V", 0.88, 0.813, 5270), ("K2V", 0.82, 0.783, 5100), ("K4V", 0.73, 0.713, 4600),
          ("K5V", 0.70, 0.701, 4440), ("K7V", 0.64, 0.630, 4050), ("M0V", 0.57, 0.588, 3850), ("M2V", 0.44, 0.446, 3560)]
BANDS = {"g": 475e-9, "TESS": 790e-9, "z": 905e-9}


def planck(w, T):
    return 1 / w ** 5 / np.expm1(0.0143878 / (w * T))


def windows(R, star, n0=133, n1=164):
    e, dur, ing = R["ephemeris"], R["shape"]["width_h"], R["shape"]["width_h"] * R["shape"]["ingress_frac"]
    rows = []
    for n in range(n0, n1 + 1):
        d = n - e["nref"]
        t = e["t0_btjd_tdb"] + d * e["p_days"]
        s = math.sqrt(e["t0_err"] ** 2 + 2 * d * e["cov"] + d * d * e["p_err"] ** 2)
        mid = Time(t - roemer(np.array([t]), star.ra.deg, star.dec.deg)[0] + 2457000, format="jd", scale="tdb").utc
        row = dict(cycle=n, mid_bjd_tdb=f"{t + 2457000:.4f}", mid_utc_at_earth=mid.strftime("%Y-%m-%d %H:%M"), err_1sigma_min=f"{s * 1440:.1f}",
                   start_utc=(mid - dur / 2 * u.h).strftime("%m-%d %H:%M"), end_utc=(mid + dur / 2 * u.h).strftime("%m-%d %H:%M"),
                   window_3sigma_h=f"{dur + 6 * s * 24:.2f}")
        moon = get_body("moon", mid)
        row["moon_sep_deg"] = f"{float(moon.separation(star, origin_mismatch='ignore').deg):.0f}"
        elong = float(get_sun(mid).separation(moon, origin_mismatch="ignore").rad)
        row["moon_lit"] = f"{(1 - math.cos(elong)) / 2:.2f}"
        h = np.linspace(-dur / 2 - 1, dur / 2 + 1, 95)
        for name, (la, lo, al) in SITES.items():
            f = AltAz(obstime=mid + h * u.h, location=EarthLocation(lat=la * u.deg, lon=lo * u.deg, height=al * u.m))
            ok = (star.transform_to(f).alt.deg > 30) & (get_sun(f.obstime).transform_to(f).alt.deg < -12)
            inside = np.abs(h) <= dur / 2
            edge = lambda c: bool(ok[np.abs(h - c) < ing + 0.25].all())
            row[name] = f"{100 * ok[inside].mean():.0f}%" + (" ingress" if edge(-dur / 2 + ing / 2) else "") + (" egress" if edge(dur / 2 - ing / 2) else "")
        rows.append(row)
    return rows


def unresolved(R):
    """A star too close to resolve that is itself eclipsed: how deep the dip looks in g and z when it is fixed in the TESS band."""
    depth, limit = R["depth_on_target_ppm"] * 1e-6, R["magnitude_limit"]["delta_mag_max"]
    rows = []
    for name, m, r, teff in DWARFS:
        f = {b: (r / 1.198) ** 2 * planck(w, teff) / planck(w, 5591) for b, w in BANDS.items()}
        frac = {b: x / (1 + x) for b, x in f.items()}
        dm = -2.5 * math.log10(f["TESS"])
        g, z = (depth * 1e6 * frac[b] / frac["TESS"] for b in ("g", "z"))
        rows.append(dict(companion=name, mass_msun=m, teff=teff, delta_mag_tess=f"{dm:.2f}", allowed_by_ingress=dm <= limit, eclipse_depth_of_companion=f"{depth / frac['TESS']:.2f}",
                         depth_g_ppm=f"{g:.0f}", depth_z_ppm=f"{z:.0f}", z_minus_g_ppm=f"{z - g:.0f}", error_needed_for_5sigma_ppm=f"{abs(z - g) / 5:.0f}"))
    return rows


def velocities(R, star):
    e, rows = R["ephemeris"], []
    for n in range(139, 150):
        for q, name in ((0.25, "lowest"), (0.75, "highest")):
            t = e["t0_btjd_tdb"] + (n + q - e["nref"]) * e["p_days"]
            rows.append(dict(cycle=n, phase=q, velocity=name, utc=Time(t + 2457000, format="jd", scale="tdb").utc.strftime("%Y-%m-%d %H:%M")))
    return rows


def save(name, rows):
    with open(f"results/{name}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    R = json.load(open("results/results.json"))["candidate"]
    t = TARGETS["candidate"]
    star = SkyCoord(t["ra"] * u.deg, t["dec"] * u.deg)
    save("windows", windows(R, star)); save("unresolved_star", unresolved(R)); save("velocity_times", velocities(R, star))
    for m in (0.1, 0.3, 1, 5, 13, 34):                    # circular, edge-on, host of 0.99 solar masses
        print(f"{m:5} Mjup  K = {28.4329 * m * 0.99 ** (-2 / 3) * (R['ephemeris']['p_days'] / 365.25) ** (-1 / 3):7.1f} m/s")
