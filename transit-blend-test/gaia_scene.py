"""Gaia DR3 stars around each target, read from MAST's public HATS copy. Writes inputs/gaia_<tic>.csv."""
import csv
import io
import sys

import astropy.units as u
import numpy as np
import pyarrow.parquet as pq
from astropy_healpix import HEALPix

from s3cube import BASE, get

ROOT = "gaia/gaia_dr3/public/hats/gaia/"
COLS = ["source_id", "ra", "dec", "pmra", "pmdec", "parallax", "phot_g_mean_mag", "bp_rp", "ruwe", "phot_variable_flag"]


class Remote(io.RawIOBase):
    """Seekable view of one S3 object, for pyarrow."""

    def __init__(self, key):
        import urllib.request
        with urllib.request.urlopen(urllib.request.Request(BASE + key, method="HEAD"), timeout=60) as r:
            self.size = int(r.headers["Content-Length"])
        self.key, self.pos = key, 0

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, o, w=0):
        self.pos = o + (0, self.pos, self.size)[w]
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        b[:n] = get(self.key, self.pos, self.pos + n - 1)
        self.pos += n
        return n


def tess_mag(g, c):
    """Stassun et al. 2019, eq. 1; stars without a colour get G - 0.43."""
    return np.where(np.isfinite(c), g - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473, g - 0.43)


def cone(ra, dec, radius=160.0):
    parts = {(int(a), int(b)) for a, b in (r.split(",")[:2] for r in get(ROOT + "partition_info.csv").decode().split()[1:])}
    rows = []
    for o in range(12):
        hp = HEALPix(2**o, order="nested")
        for p in hp.cone_search_lonlat(ra * u.deg, dec * u.deg, radius * u.arcsec):
            if (o, int(p)) not in parts:
                continue
            f = pq.ParquetFile(io.BufferedReader(Remote(f"{ROOT}dataset/Norder={o}/Dir={int(p) // 10000 * 10000}/Npix={int(p)}.parquet"), 2**20))
            r = radius / 3600
            for g in range(f.num_row_groups):
                st = {f.schema_arrow.names[j]: f.metadata.row_group(g).column(j).statistics for j in range(f.metadata.num_columns)
                      if f.metadata.row_group(g).column(j).path_in_schema in ("ra", "dec")}
                if st.get("dec") and (st["dec"].min > dec + r or st["dec"].max < dec - r):
                    continue
                t = f.read_row_group(g, columns=COLS).to_pandas()
                d = 3600 * np.hypot((t.ra - ra) * np.cos(np.radians(dec)), t.dec - dec)
                rows += t[d < radius].assign(sep=d[d < radius]).to_dict("records")
    return sorted(rows, key=lambda r: r["sep"])


if __name__ == "__main__":
    from targets import TARGETS
    for t in TARGETS.values():
        rows = cone(t["ra"], t["dec"])
        for r in rows:
            r["tmag"] = round(float(tess_mag(np.float64(r["phot_g_mean_mag"]), np.float64(r["bp_rp"] if r["bp_rp"] is not None else np.nan))), 4)
        with open(f"inputs/gaia_{t['tic']}.csv", "w", newline="") as f:
            w = csv.DictWriter(f, COLS + ["sep", "tmag"]); w.writeheader(); w.writerows(rows)
        print(t["tic"], len(rows), file=sys.stderr)
