"""Byte-range reader for the TESS FFI cubes in MAST's public S3 bucket (stpubdata). No credentials needed."""
import time
import urllib.request

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

BASE = "https://stpubdata.s3.amazonaws.com/"


def get(key, lo=None, hi=None):
    """GET one object, or bytes lo..hi (inclusive). Retries only dropped connections."""
    head = {} if lo is None else {"Range": f"bytes={lo}-{hi}"}
    for k in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(BASE + key, headers=head), timeout=180) as r:
                return r.read()
        except urllib.error.HTTPError:
            raise
        except OSError:
            if k == 3:
                raise
            time.sleep(2 ** k)


def _header(key, off):
    """Header starting at byte `off`; returns (header, offset of its data)."""
    buf = b""
    while True:
        buf += get(key, off + len(buf), off + len(buf) + 28799)
        for i in range(2880, len(buf) + 1, 2880):
            if b"END" + b" " * 77 in buf[i - 2880:i]:
                return fits.Header.fromstring(buf[:i].decode("ascii", "replace")), off + i


class Cube:
    """Axes: [row][column][time][flux, error], big-endian float32, then one table row of FFI header per time."""

    def __init__(self, sector, camera, ccd):
        self.key = f"tess/public/mast/tess-s{sector:04d}-{camera}-{ccd}-cube.fits"
        _, o = _header(self.key, 0)
        h, self.data0 = _header(self.key, o)
        self.nt, self.nx, self.ny = h["NAXIS2"], h["NAXIS3"], h["NAXIS4"]
        size = 8 * self.nt * self.nx * self.ny
        self.th, self.tab0 = _header(self.key, self.data0 + -(-size // 2880) * 2880)
        w, n = self.th["NAXIS1"], self.th["NAXIS2"]
        raw = bytearray()
        while len(raw) < w * n:
            raw += get(self.key, self.tab0 + len(raw), min(self.tab0 + len(raw) + 2 ** 25, self.tab0 + w * n) - 1)
        self.table = np.frombuffer(bytes(raw), dtype=fits.ColDefs(fits.BinTableHDU.from_columns(
            [fits.Column(self.th[f"TTYPE{i}"], self.th[f"TFORM{i}"]) for i in range(1, self.th["TFIELDS"] + 1)]
        ).columns).dtype.newbyteorder(">"))

    def col(self, name):
        return np.array(self.table[name]).astype(float)

    def wcs(self, i):
        """WCS of frame i, from its FFI header row. Pixel (0, 0) is the first pixel stored in the cube."""
        h = fits.Header()
        for n in self.table.dtype.names:
            if n.endswith("P") and n != "AP_ORDER" and n != "BP_ORDER":
                continue                                            # the second, pixel-only WCS
            if n.startswith(("CTYPE", "CRVAL", "CRPIX", "CD1_", "CD2_", "A_", "B_", "AP_", "BP_", "RADESYS", "EQUINOX")):
                v = self.table[n][i]
                if isinstance(v, bytes):
                    h[n] = v.decode().strip()
                elif np.isfinite(v):
                    h[n] = float(v)
        for n in ("A_ORDER", "B_ORDER", "AP_ORDER", "BP_ORDER"):
            if n in h:
                h[n] = int(h[n])
        h["NAXIS"], h["WCSAXES"] = 2, 2
        return WCS(h, relax=True)

    def cut(self, x0, y0, n, i0, i1):
        """Flux and error, shape (time, n, n), for frames i0..i1 and the n by n box whose corner is (x0, y0)."""
        out = np.empty((2, i1 - i0, n, n), np.float32)
        for j in range(n):
            o = self.data0 + 8 * self.nt * ((y0 + j) * self.nx + x0)
            row = np.frombuffer(get(self.key, o, o + 8 * self.nt * n - 1), ">f4").reshape(n, self.nt, 2)
            out[0, :, j], out[1, :, j] = row[:, i0:i1, 0].T, row[:, i0:i1, 1].T
        return out
