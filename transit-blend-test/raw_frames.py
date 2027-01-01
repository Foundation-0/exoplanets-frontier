"""Amendment 1: the raw counts behind the frames SPOC zero-filled in sectors 96 and 105. Writes inputs/raw_s<sector>.npz."""
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from fetch import N
from s3cube import Cube, _header, get
from targets import TARGETS


def fetch_raw(sec, cam, ccd):
    d = np.load(f"inputs/candidate_s{sec:04d}.npz")
    c = Cube(sec, cam, ccd)
    raw = (c.col("TSTART") + c.col("TSTOP")) / 2
    shift = d["shift_s"] / 86400
    ix = [int(np.argmin(abs(raw + shift - t))) for t in d["time"]]
    assert np.max(abs(raw[ix] + shift - d["time"])) < 5e-5 and len(set(ix)) == len(ix)
    x0, y0 = d["corner"]

    def one(i):
        name = c.table["FFI_FILE"][i].decode().strip().split("/")[-1].replace("_ffic", "_ffir")
        key = f"tess/public/ffi/s{sec:04d}/{name[4:8]}/{name[8:11]}/{cam}-{ccd}/{name}"
        head = get(key, 0, 40319)
        k = 0
        for _ in range(2):                  # primary header, then the image header; neither holds data before the image
            while b"END" + b" " * 77 not in head[k:k + 2880]:
                k += 2880
            k += 2880
        w = c.nx * 4
        b = np.frombuffer(get(key, k + y0 * w, k + (y0 + N) * w - 1), ">i4").reshape(N, c.nx)
        return b[:, x0:x0 + N].astype(np.int32)

    with ThreadPoolExecutor(24) as ex:
        counts = np.array(list(ex.map(one, ix)))
    np.savez_compressed(f"inputs/raw_s{sec:04d}.npz", counts=counts)
    print(sec, counts.shape, "counts", counts.min(), counts.max(), flush=True)


if __name__ == "__main__":
    for e in TARGETS["candidate"]["events"]:
        if e[0] in (96, 105):
            fetch_raw(*e[:3])
