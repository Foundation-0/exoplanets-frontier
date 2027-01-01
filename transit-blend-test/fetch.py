"""Cut 13x13 pixels around every event out of the public FFI cubes. Writes inputs/<name>_s<sector>.npz. About a minute."""
import sys
from concurrent.futures import ProcessPoolExecutor

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from s3cube import Cube
from targets import TARGETS

iers.conf.auto_download = False
N, HALF = 13, 0.6
BAD = 1 | 2 | 4 | 8 | 32 | 128          # attitude tweak, safe mode, coarse point, Earth point, desaturation, manual exclude


def roemer(btjd, ra, dec):
    """Light travel time (days) from the Earth to the barycentre along the star. TESS orbits within 1.3 light-seconds of Earth."""
    e = get_body_barycentric("earth", Time(btjd + 2457000, format="jd", scale="tdb")).xyz.to_value(u.AU)
    return SkyCoord(ra * u.deg, dec * u.deg).cartesian.xyz.value @ e * 499.004784 / 86400


def one(job):
    name, (sec, cam, ccd, n) = job
    t = TARGETS[name]
    c = Cube(sec, cam, ccd)
    raw = (c.col("TSTART") + c.col("TSTOP")) / 2
    ccd_centre = c.col("BARYCORR")
    time = raw - ccd_centre
    good = raw > 0
    time[good] += roemer(raw[good], t["ra"], t["dec"])
    tc = t["t0"] + n * t["p"]
    ix = np.where(good & (abs(time - tc) < HALF))[0]
    i0, i1 = ix[0], ix[-1] + 1
    # a frame near the dip whose header carries a real astrometric solution
    for i in sorted(ix, key=lambda k: abs(time[k] - tc)):
        if np.isfinite(c.table["CRVAL1"][i]) and c.table["CRVAL1"][i] != 0 and np.isfinite(c.table["A_2_0"][i]):
            break
    w = c.wcs(i)
    x, y = w.all_world2pix([[t["ra"], t["dec"]]], 0)[0]
    x0, y0 = int(round(x)) - N // 2, int(round(y)) - N // 2
    flux, err = c.cut(x0, y0, N, i0, i1)
    q = c.col("DQUALITY")[i0:i1].astype(int)
    keep = (q & BAD == 0) & good[i0:i1]
    # local plane mapping: arcsec east/north of the target -> pixels
    d = 20 / 3600
    px = w.all_world2pix([[t["ra"] + d / np.cos(np.radians(t["dec"])), t["dec"]], [t["ra"], t["dec"] + d]], 0) - [x, y]
    np.savez_compressed(f"inputs/{name}_s{sec:04d}.npz", time=time[i0:i1][keep], flux=flux[keep], err=err[keep], quality=q[keep],
                        target_xy=np.array([x - x0, y - y0]), en2px=(px / 20).T, corner=[x0, y0], cycle=n, sector=sec,
                        exptime=np.median(np.diff(raw[ix])), shift_s=86400 * np.median((time - raw)[ix]), wcs_frame=i)
    return f"{name} S{sec} cycle {n}: {keep.sum()} frames, target at {x:.2f} {y:.2f}, star minus CCD-centre time {86400*np.median((time-raw)[ix]):+.1f} s"


if __name__ == "__main__":
    jobs = [(k, e) for k in (sys.argv[1:] or TARGETS) for e in TARGETS[k]["events"]]
    with ProcessPoolExecutor(7) as ex:
        for r in ex.map(one, jobs):
            print(r, flush=True)
