"""Runs every test in PROTOCOL.md from the files in inputs/. Writes results/results.json and results/events.csv."""
import csv
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import least_squares

from model import Ephemeris, fit_scene, linear, moffat, red_noise, trapezoid, twin_offset
from targets import TARGETS

# Sources in TIC 8 that Gaia DR3 does not list: id, RA, Dec, Tmag. Their flux is left free.
EXTRA = {235684392: [("TIC 10001446717", 288.135895, 77.933334, 13.836)]}
LIMB = 1.25                     # limb darkening deepens a central dip by less than this; keeps test D on the safe side


def stars(t, epoch):
    """Gaia stars as arcsec east and north of the catalogue position used for the cutout, at the epoch of the event."""
    rows = list(csv.DictReader(open(f"inputs/gaia_{t['tic']}.csv")))
    f = lambda r, k: float(r[k]) if r[k] not in ("", "nan") else 0.0
    yr = (epoch + 2457000 - 2457389.0) / 365.25
    en = np.array([[(f(r, "ra") - t["ra"]) * np.cos(np.radians(t["dec"])) * 3600 + f(r, "pmra") / 1000 * yr,
                    (f(r, "dec") - t["dec"]) * 3600 + f(r, "pmdec") / 1000 * yr] for r in rows])
    ids, mag = [r["source_id"] for r in rows], [f(r, "tmag") for r in rows]
    for i, ra, dec, m in EXTRA.get(t["tic"], []):
        ids.append(i), mag.append(m)
        en = np.vstack([en, [(ra - t["ra"]) * np.cos(np.radians(t["dec"])) * 3600, (dec - t["dec"]) * 3600]])
    return ids, en, 10 ** (-0.4 * (np.array(mag) - mag[0]))


def prepare(name, ev):
    t = TARGETS[name]
    d = np.load(f"inputs/{name}_s{ev[0]:04d}.npz")
    full = (d["flux"] != 0).any((1, 2))
    h = (d["time"] - t["t0"] - ev[3] * t["p"]) * 24
    dip = np.abs(h) < t["dur"] / 2
    cover = float(full[dip].mean())
    if cover < 0.8:
        return dict(name=name, sector=ev[0], cycle=ev[3], usable=False, cover=cover)
    F, h = d["flux"][full].astype(float), h[full]
    ny, nx = F.shape[1:]
    med = np.median(F, 0)
    dark = med <= np.quantile(med, 0.4)                      # background plane from the faintest pixels
    gy, gx = np.mgrid[:ny, :nx]
    A = np.column_stack([np.ones(dark.sum()), gx[dark], gy[dark]])
    c = np.linalg.lstsq(A, (F[:, dark] - med[dark]).T, rcond=None)[0]
    F -= (c[0][:, None, None] + c[1][:, None, None] * gx + c[2][:, None, None] * gy)
    F -= np.median(med[dark])
    ids, en, rel = stars(t, float(np.median(d["time"])))
    xy = en @ d["en2px"].T + d["target_xy"]
    near = (np.abs(xy - 6) < 8.5).all(1) & (rel > 10 ** (-0.4 * 6))
    return dict(name=name, sector=ev[0], cycle=ev[3], usable=True, cover=cover, F=F, h=h, ids=ids, en=en, rel=rel, xy=xy, near=near,
                en2px=d["en2px"], exp_h=float(d["exptime"]) * 24, t_ref=t["t0"] + ev[3] * t["p"])


def images(e, dur):
    """Direct image, lost-light image and its error, after a straight line in time for each pixel."""
    h, out, inn = e["h"], np.abs(e["h"]) > 0.62 * dur, np.abs(e["h"]) < 0.5 * dur - 0.5 * e["exp_h"] - 0.3
    L = np.column_stack([np.ones(len(h)), h])
    flat = e["F"].reshape(len(h), -1)
    r = flat - L @ np.linalg.lstsq(L[out], flat[out], rcond=None)[0]
    shape = e["F"].shape[1:]
    sd = 1.4826 * np.median(np.abs(r[out]), 0)
    lost = -r[inn].mean(0)
    # red noise of each pixel over the length of the dip, from equal stretches outside it
    k = max(int(inn.sum() // 2), 1)
    o = r[out]
    m = len(o) // k
    red = o[:m * k].reshape(m, k, -1).mean(1).std(0, ddof=1) / np.sqrt(2) if m > 3 else 0
    err = np.maximum(sd * np.sqrt(1 / inn.sum() + 1 / out.sum()), red)
    return flat[out].mean(0).reshape(shape), (sd / np.sqrt(out.sum())).reshape(shape), lost.reshape(shape), err.reshape(shape)


def aperture(e, half):
    x, y = np.round(e["xy"][0]).astype(int)
    return slice(y - half, y + half + 1), slice(x - half, x + half + 1)


def position(e, dur):
    img, ierr, lost, lerr = images(e, dur)
    idx = np.where(e["near"])[0]
    shift, p, flux, others = fit_scene(img, ierr, e["xy"][idx], e["rel"][idx], np.array([e["ids"][i].startswith("TIC") for i in idx]))
    off, cov, ratio, c2 = twin_offset(img, others, lost, lerr, p, e["xy"][0] + shift)
    back = np.linalg.inv(e["en2px"])
    e.update(psf=p, shift=shift, img=img, lost=lost, offset=back @ off, offcov=back @ cov @ back.T, lost_ppm=1e6 * ratio, c2=c2,
             others=others)
    for half in (1, 2):
        s = aperture(e, half)
        e[f"lc{half}"] = e["F"][:, s[0], s[1]].sum((1, 2)) / img[s].sum()
        e[f"share{half}"] = float(1 - others[s].sum() / img[s].sum())      # target's own share of the light in the aperture


def fit_dips(evs, dur, key="lc1", order=1, shape=None):
    """One trapezoid for all events (fixed if `shape` is given), free time and polynomial for each."""
    for e in evs:
        o = np.abs(e["h"]) > 0.62 * dur
        r = e[key][o] - np.polyval(np.polyfit(e["h"][o], e[key][o], order), e["h"][o])
        e["sig"] = 1.4826 * np.median(np.abs(r - np.median(r)))
        e["beta"] = red_noise(r, e["exp_h"])

    def one(e, tc, w, g):
        T = trapezoid(e["h"] - tc, w, g, e["exp_h"])
        s = np.full(len(T), e["sig"] * e["beta"])
        return T, np.column_stack([-T] + [e["h"] ** k for k in range(order + 1)]), s

    def res(q, full=False):
        w, g, depth = q[0], q[0] * q[1], q[2]
        out = []
        for e, tc in zip(evs, q[3:]):
            T, A, s = one(e, tc, w, g)
            y = e[key] + depth * 1e-3 * T
            c, _, _ = linear(A[:, 1:], y, s)
            r = (y - A[:, 1:] @ c) / s
            out.append(r)
        return out if full else np.concatenate(out)

    if shape is None:
        q0 = np.r_[dur, 0.12, 1e3 * evs[0].get("lost_ppm", 7000) / 1e6, np.zeros(len(evs))]
        lo, hi = np.r_[0.5 * dur, 0.01, 0, -2 * np.ones(len(evs))], np.r_[1.6 * dur, 0.5, 60, 2 * np.ones(len(evs))]
        best = min((least_squares(res, np.clip(np.r_[q0[0], g, q0[2:]], lo + 1e-6, hi - 1e-6), bounds=(lo, hi), x_scale=np.r_[.3, .05, .3, .1 * np.ones(len(evs))], diff_step=1e-4)
                    for g in (0.08, 0.2, 0.4)), key=lambda r: r.cost)
        cov = np.linalg.inv(best.jac.T @ best.jac)
        for e, tc, s in zip(evs, best.x[3:], np.sqrt(np.diag(cov))[3:]):
            e["tc"], e["tc_err"] = e["t_ref"] + tc / 24, s / 24
        # profile the ingress fraction: where chi2 rises by 9
        grid = np.linspace(0.01, 0.5, 50)
        prof = []
        for g in grid:
            f = lambda q: res(np.r_[q[0], g, q[1:]])
            prof.append(2 * least_squares(f, np.delete(best.x, 1), x_scale=np.r_[.3, .3, .1 * np.ones(len(evs))]).cost)
        prof = np.array(prof) - 2 * best.cost
        up = grid[prof < 9].max() if (prof < 9).any() else best.x[1]
        return dict(width_h=best.x[0], width_err=np.sqrt(cov[0, 0]), ingress_frac=best.x[1], ingress_frac_max=float(up), depth_ppm=best.x[2] * 1e3,
                    depth_err=np.sqrt(cov[2, 2]) * 1e3, chi2=2 * best.cost, points=int(sum(len(e["h"]) for e in evs)), q=best.x)
    for e in evs:
        T, A, s = one(e, (e.get("tc", e["t_ref"]) - e["t_ref"]) * 24, shape["width_h"], shape["width_h"] * shape["ingress_frac"])
        c, cov, _ = linear(A, e[key], s)
        e["d_" + key], e["d_" + key + "_err"] = 1e6 * c[0], 1e6 * np.sqrt(cov[0, 0])


def mean_offset(evs):
    """Weighted mean of the offsets; the error is the larger of the formal one and the scatter between events."""
    W = [np.linalg.inv(e["offcov"]) for e in evs]
    C = np.linalg.inv(sum(W))
    m = C @ sum(w @ e["offset"] for w, e in zip(W, evs))
    d = np.array([e["offset"] - m for e in evs])
    chi2 = sum(x @ w @ x for x, w in zip(d, W)) / (2 * len(evs) - 2)
    return m, C * max(1, chi2), chi2


def sigma_from(m, C, point):
    """Distance in the sense of a Gaussian in two dimensions, quoted as the one-dimensional sigma of equal probability."""
    from scipy.stats import chi2, norm
    d = m - point
    return float(norm.isf(chi2.logsf(d @ np.linalg.solve(C, d), 2) and np.exp(chi2.logsf(d @ np.linalg.solve(C, d), 2)) / 2)) \
        if d @ np.linalg.solve(C, d) < 1400 else float(np.sqrt(d @ np.linalg.solve(C, d)))


def run(name):
    t = TARGETS[name]
    allv = [prepare(name, ev) for ev in t["events"]]
    evs = [e for e in allv if e["usable"]]
    for e in evs:
        position(e, t["dur"])
        fit_dips([e], t["dur"], shape=dict(width_h=t["dur"], ingress_frac=0.15))
        if e["d_lc1"] < 5 * e["d_lc1_err"]:
            e["usable"] = False
    evs = [e for e in evs if e["usable"]]
    shape = fit_dips(evs, t["dur"])
    quad = [dict(e) for e in evs]
    fit_dips(quad, t["dur"], order=2)
    for k in ("lc1", "lc2"):
        fit_dips(evs, t["dur"], key=k, shape=shape)
    fit_dips(evs, t["dur"], key="lc1", shape=shape)
    m, C, c2 = mean_offset(evs)
    # B: every star that could do it with a total eclipse
    depth = np.average([e["d_lc1"] / e["share1"] for e in evs], weights=[e["d_lc1_err"] ** -2 for e in evs]) * 1e-6
    k_max = shape["ingress_frac_max"]                         # = (1 - tF/tT) / 2 ; radius ratio at zero impact parameter:
    k_max = k_max / (1 - k_max)
    need = depth / min(1.0, LIMB * k_max ** 2)
    ref = evs[len(evs) // 2]
    cand = [dict(source_id=ref["ids"][i], sep_arcsec=float(np.hypot(*(ref["en"][i] - ref["en"][0]))), flux_ratio=float(ref["rel"][i]),
                 eclipse_needed=float(depth / ref["rel"][i]), bright_enough_for_shape=bool(ref["rel"][i] >= need),
                 sigma=sigma_from(m, C, ref["en"][i] - ref["en"][0])) for i in range(1, len(ref["ids"])) if ref["rel"][i] >= depth]
    # C: same dip in two apertures, each corrected for other stars. Paired through the difference light curve.
    for e in evs:
        e["lcdiff"] = e["lc2"] / e["share2"] - e["lc1"] / e["share1"]
    fit_dips(evs, t["dur"], key="lcdiff", shape=shape)
    w = np.array([e["d_lcdiff_err"] ** -2 for e in evs])
    dd = np.array([e["d_lcdiff"] for e in evs])
    cm, cs = float(np.average(dd, weights=w)), float(w.sum() ** -0.5)
    cs *= max(1, np.sqrt(float((w * (dd - cm) ** 2).sum()) / (len(evs) - 1)))
    fit_dips(evs, t["dur"], key="lc1", shape=shape)          # leaves sig and beta as used for the times
    # E: odd and even cycles
    def avg(s):
        g = [e for e in evs if e["cycle"] % 2 == s]
        W = np.array([e["d_lc1_err"] ** -2 for e in g])
        return (float(np.average([e["d_lc1"] / e["share1"] for e in g], weights=W)), float(W.sum() ** -0.5)) if g else (np.nan, np.nan)
    odd, even = avg(1), avg(0)
    dv, dw = np.array([e["d_lc1"] / e["share1"] for e in evs]), np.array([e["d_lc1_err"] ** -2 for e in evs])
    depth_chi2 = float((dw * (dv - np.average(dv, weights=dw)) ** 2).sum() / (len(evs) - 1))
    # A: leave one out, and the last event from the earlier ones
    n, tc, s = [np.array([e[k] for e in evs], float) for k in ("cycle", "tc", "tc_err")]
    eph = Ephemeris(n, tc, s)
    loo = []
    for i in range(len(evs)):
        k = np.arange(len(evs)) != i
        pr, ps = Ephemeris(n[k], tc[k], s[k])(n[i])
        loo.append(dict(sector=evs[i]["sector"], predicted=float(pr), predicted_err_min=float(ps * 1440), miss_min=float((tc[i] - pr) * 1440),
                        sigma=float((tc[i] - pr) / np.hypot(ps, s[i]))))
    res = dict(tic=t["tic"], events_used=[e["sector"] for e in evs], dropped=[dict(sector=e["sector"], cover=e["cover"]) for e in allv if not e["usable"]],
               shape={k: v for k, v in shape.items() if k != "q"}, depth_on_target_ppm=depth * 1e6,
               ephemeris=dict(nref=eph.nref, t0_btjd_tdb=eph.t0, p_days=eph.p, t0_err=float(eph.cov[0, 0] ** .5), p_err=float(eph.cov[1, 1] ** .5),
                              cov=float(eph.cov[0, 1]), chi2=eph.chi2, dof=eph.dof, inflate=float(eph.inflate)),
               leave_one_out=loo, quadratic_baseline_shift_min=[float((a["tc"] - b["tc"]) * 1440) for a, b in zip(quad, evs)],
               offset=dict(east_arcsec=float(m[0]), north_arcsec=float(m[1]), err_east=float(C[0, 0] ** .5), err_north=float(C[1, 1] ** .5),
                           size=float(np.hypot(*m)), sigma_from_target=sigma_from(m, C, np.zeros(2)), scatter_chi2=float(c2)),
               stars_that_could=cand, magnitude_limit=dict(k_max=float(k_max), flux_ratio_needed=float(need), delta_mag_max=float(-2.5 * np.log10(need)),
                                                           delta_mag_total_eclipse=float(-2.5 * np.log10(depth))),
               aperture=dict(wide_minus_narrow_ppm=cm, err=cs, sigma=cm / cs), odd=odd, even=even, depth_scatter_chi2=depth_chi2, odd_even_sigma=(odd[0] - even[0]) / np.hypot(odd[1], even[1]))
    return res, evs


def spoc_check(eph, shape):
    """Same telescope, other reduction: SPOC 2-minute light curves. Dip times, then any other dip, including half phase."""
    rows = np.array([[float(x) for x in r.values()] for r in csv.DictReader(open("inputs/spoc_2min_binned.csv"))])
    out = {}
    for sec, n in ((29, 32), (69, 79)):
        r = rows[rows[:, 0] == sec]
        tref = eph(n)[0]
        k = np.abs(r[:, 1] - tref) < 0.6
        e = dict(h=(r[k, 1] - tref) * 24, lc=r[k, 2], exp_h=1 / 6, t_ref=tref, sector=sec, cycle=n)
        fit_dips([e], shape["width_h"], key="lc")                 # own shape, free time
        fit_dips([e], shape["width_h"], key="lc", shape=shape)     # depth at the shape found in the full-frame images
        t, f = r[:, 1], r[:, 2].copy()
        f /= np.array([np.median(f[np.abs(t - x) < 0.75]) for x in t])
        half, mask = shape["width_h"] / 48, np.abs(t - tref) > 0.25
        sd = 1.4826 * np.median(np.abs(f[mask] - 1))
        box = []
        for x in np.arange(t.min() + half, t.max() - half, 1 / 48):
            q = np.abs(t - x) < half
            if q.sum() > 0.7 * half * 288:
                box.append((x, 1 - f[q].mean()))
        box = np.array(box)
        away = np.abs(box[:, 0] - tref) > 0.35
        noise = 1.4826 * np.median(np.abs(box[away, 1]))
        j = np.argmax(np.where(away, box[:, 1], -1))
        fold = {}
        for div in (2, 3, 4):
            for m in range(-div * 2, div * 2 + 1):
                x = tref + m * eph.p / div
                i = np.argmin(np.abs(box[:, 0] - x))
                if m % div and abs(box[i, 0] - x) < 0.03:
                    fold[f"P/{div}, {m:+d}"] = [float(x), float(1e6 * box[i, 1])]
        out[sec] = dict(tc=float(e["tc"]), err=float(e["tc_err"]), depth_ppm=float(e["d_lc"]), depth_err=float(e["d_lc_err"]), box_noise_ppm=float(1e6 * noise),
                        deepest_other_btjd=float(box[j, 0]), deepest_other_ppm=float(1e6 * box[j, 1]), at_fractions_of_period=fold)
    return out


def phases_covered(eph, width_h):
    """Share of the orbit for which the two 2-minute sectors would have shown a second dip of the same length."""
    rows = np.array([[float(x) for x in r.values()] for r in csv.DictReader(open("inputs/spoc_2min_binned.csv"))])
    ph = np.linspace(0, 1, 2000, endpoint=False)
    seen = np.zeros(len(ph), bool)
    for n in (32, 79):
        for k in (-1, 0):
            x = eph(n)[0] + (ph + k) * eph.p
            c = np.searchsorted(rows[:, 1], x + width_h / 48) - np.searchsorted(rows[:, 1], x - width_h / 48)
            seen |= c > 0.7 * width_h * 6
    return float(seen.mean())


def published(eph, evs):
    """This work against published times and ephemerides; the comparison is made at the next dips of 2027."""
    L = json.load(open("inputs/published.json"))
    got = {e["cycle"]: (e["tc"], e["tc_err"]) for e in evs}
    out = dict(events=[dict(cycle=x["cycle"], minus_this_work_min=(x["t"] - got[x["cycle"]][0]) * 1440, err_min=1440 * np.hypot(got[x["cycle"]][1], x["err"] or 0),
                            source=x["source"].split(",")[0]) for x in L["events_btjd_tdb"]], at_cycle_135=[])
    here, err = eph(135)
    for x in L["ephemerides"]:
        n = round((x["t_ref_btjd"] - eph(0)[0]) / eph.p)
        t = x["t_ref_btjd"] + (135 - n) * x["p"]
        e = None if x["p_err"] is None else float(np.hypot(x["err_ref_min"], (135 - n) * x["p_err"] * 1440))
        out["at_cycle_135"].append(dict(name=x["name"], minus_this_work_min=float((t - here) * 1440), their_err_min=e, our_err_min=float(err * 1440)))
    d = L["spoc_dv"]
    out["spoc_period_sigma"] = float((d["period_over_47"] - eph.p) / np.hypot(d["period_over_47_err"], eph.cov[1, 1] ** .5))
    return out


def density(p, width_h, depth, m=0.99, r=1.198):
    """Is the dip as long as it should be if it happens on this star? TIC mass and radius, circular orbit."""
    a, k = 4.2083 * (m / r ** 3) ** (1 / 3) * p ** (2 / 3), np.sqrt(depth)
    longest = p * 24 / np.pi * np.arcsin((1 + k) / a)
    b = np.sqrt(max(0, (1 + k) ** 2 - (a * np.sin(np.pi * width_h / 24 / p)) ** 2))
    ingress = (1 - np.sqrt(((1 - k) ** 2 - b ** 2) / ((1 + k) ** 2 - b ** 2))) / 2
    return dict(a_over_r=float(a), longest_possible_h=float(longest), impact_parameter=float(b), ingress_frac_expected=float(ingress))


def velocity(name, eph, mstar):
    """Gaia DR4 velocities (from pull request 15) at this ephemeris: circular orbit, companion mass limit at 3 sigma."""
    r = [x for x in csv.DictReader(open("inputs/gaia_dr4_rv.csv")) if x["name"] == name and x["valid"] == "1"]
    if len(r) < 8:
        return None
    t, v, s = (np.array([float(x[k]) for x in r]) for k in ("t", "rv", "err"))
    ph = 2 * np.pi * (t + 2455197.5 - 2457000 - eph.t0) / eph.p
    c, cov, chi2 = linear(np.column_stack([np.ones(len(t)), -np.sin(ph), np.cos(ph)]), v, s)
    f = np.sqrt(max(1, chi2 / (len(t) - 3)))
    K, sK = c[1], f * cov[1, 1] ** .5
    kmax, m = K + 3 * sK, 0.001
    for _ in range(100):
        m = kmax / 212.9 * eph.p ** (1 / 3) * (mstar + m) ** (2 / 3)
    return dict(n=len(t), K_kms=float(K), err=float(sK), companion_mass_max_mjup=float(m / 9.5458e-4))


def verdicts(R):
    """The table in PROTOCOL.md, applied by rule."""
    def three(s, lo=3, hi=5):
        return "pass" if abs(s) <= lo else "falsified" if abs(s) > hi else "undecided"
    c, p, b = R["candidate"], R["planet"], R["blend"]
    named = next(x for x in b["stars_that_could"] if x["source_id"] == "2293014800894828032")
    gate = p["offset"]["sigma_from_target"] <= 3 and b["offset"]["sigma_from_target"] > 3 and named["sigma"] < b["offset"]["sigma_from_target"]
    near = min(x["sigma"] for x in c["stars_that_could"])
    at_half = [v[1] / s["box_noise_ppm"] for s in c["spoc_2min"].values() for k, v in s["at_fractions_of_period"].items() if k.startswith("P/2")]
    return dict(gate=dict(passed=bool(gate), planet_sigma_from_star=p["offset"]["sigma_from_target"], blend_sigma_from_target=b["offset"]["sigma_from_target"],
                          blend_sigma_from_named_star=named["sigma"]),
                A_timing=three(c["leave_one_out"][-1]["sigma"]),
                B_position="no verdict" if not gate else "pass" if c["offset"]["sigma_from_target"] <= 3 and near > 5 else "undecided",
                C_aperture=three(c["aperture"]["sigma"]),
                D_brightness="pass" if not any(x["bright_enough_for_shape"] and x["sigma"] <= 5 for x in c["stars_that_could"]) else "undecided",
                E_odd_even=three(c["odd_even_sigma"]), E_half_phase="pass" if max(at_half) <= 3 else "undecided")


if __name__ == "__main__":
    import os
    os.makedirs("results", exist_ok=True)
    R, rows = {}, []
    with ProcessPoolExecutor(3) as ex:
        done = dict(zip(TARGETS, ex.map(run, TARGETS)))
    for name in TARGETS:
        R[name], evs = done[name]
        for e in evs:
            rows.append(dict(star=name, sector=e["sector"], cycle=e["cycle"], tc_btjd_tdb=f"{e['tc']:.6f}", tc_err_min=f"{e['tc_err']*1440:.2f}",
                             depth_3x3_ppm=f"{e['d_lc1']/e['share1']:.0f}", depth_err_ppm=f"{e['d_lc1_err']/e['share1']:.0f}", target_share_3x3=f"{e['share1']:.4f}",
                             target_share_5x5=f"{e['share2']:.4f}", offset_east_arcsec=f"{e['offset'][0]:.2f}", offset_north_arcsec=f"{e['offset'][1]:.2f}",
                             err_east=f"{e['offcov'][0,0]**.5:.2f}", err_north=f"{e['offcov'][1,1]**.5:.2f}", image_fit_chi2=f"{e['c2']:.2f}", red_noise=f"{e['beta']:.2f}"))
        ep = R[name]["ephemeris"]
        E = Ephemeris([e["cycle"] for e in evs], [e["tc"] for e in evs], [e["tc_err"] for e in evs])
        if name == "candidate":
            R[name]["spoc_2min"] = spoc_check(E, R[name]["shape"])
            R[name]["phases_covered_2min"] = phases_covered(E, R[name]["shape"]["width_h"])
            R[name]["published"] = published(E, evs)
            R[name]["duration_check"] = density(E.p, R[name]["shape"]["width_h"], R[name]["depth_on_target_ppm"] * 1e-6)
        R[name]["gaia_dr4_velocity"] = velocity(name, E, 0.99)
    R["verdicts"] = verdicts(R)
    json.dump(R, open("results/results.json", "w"), indent=1)
    with open("results/events.csv", "w", newline="") as f:
        w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
    print(json.dumps(R, indent=1))
