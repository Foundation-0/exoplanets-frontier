"""Read the Gaia DR4 epoch velocities of the targets from ESA's bulk files. Usage: fetch_rv.py TARGETS.csv OUT.csv WORK_DIR

The table rvs_epoch_parameters_single is 2,158 Parquet files, 320 GB. Only five columns are read, by HTTP range
request, and only from files whose source_id range holds a target. Resumes from WORK_DIR. Needs pyarrow, numpy, requests.
"""
import csv, io, os, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pyarrow.parquet as pq
import requests

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"
COLS = ["source_id", "rv_validity_flag", "radial_velocity", "radial_velocity_error", "obs_time_rv"]
local = threading.local()


class Remote(io.RawIOBase):
    """A read-only file made of HTTP range requests. The footer is fetched once."""
    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
        self.a = max(0, size - 65536)
        self.tail = self._get(self.a, size)

    def _get(self, a, b):
        if not hasattr(local, "s"):
            local.s = requests.Session()
        for k in range(6):
            try:
                r = local.s.get(self.url, headers={"Range": f"bytes={a}-{b - 1}"}, timeout=90)
                if r.status_code == 206 and len(r.content) == b - a:
                    return r.content
                err = r.status_code
            except requests.RequestException as e:
                err = repr(e)[:100]
            time.sleep(2 * (k + 1))
        raise IOError(f"{self.url} {a}-{b}: {err}")

    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos

    def seek(self, o, w=0):
        self.pos = o if w == 0 else self.pos + o if w == 1 else self.size + o
        return self.pos

    def read(self, n=-1):
        n = self.size - self.pos if n is None or n < 0 else min(n, self.size - self.pos)
        a, b = self.pos, self.pos + n
        self.pos = b
        return b"" if n <= 0 else self.tail[a - self.a:b - self.a] if a >= self.a else self._get(a, b)


def main():
    src, out, work = sys.argv[1:4]
    os.makedirs(work, exist_ok=True)
    ids = np.array(sorted({int(r["source_id"]) for r in csv.DictReader(open(src)) if r["source_id"]
                           and r["external_apparent_grvs"] and float(r["external_apparent_grvs"]) <= 14
                           and r["phase_err"] and float(r["phase_err"]) <= 0.1}), dtype=np.int64)
    files = [l.split() for l in requests.get(BASE + "_data_file_sizes.txt", timeout=60).text.splitlines() if ".parquet" in l]
    print(len(ids), "stars,", len(files), "files", flush=True)
    done = [0]
    t0 = time.time()

    def job(x):
        name, size = x[0][2:], int(x[1])
        dst = f"{work}/{os.path.basename(name)[:-8]}.npy"
        if not os.path.exists(dst):
            f = pq.ParquetFile(Remote(BASE + name, size), pre_buffer=False)
            parts = []
            for g in range(f.metadata.num_row_groups):
                rg = f.metadata.row_group(g)
                st = next(rg.column(i).statistics for i in range(rg.num_columns) if rg.column(i).path_in_schema == "source_id")
                want = ids[(ids >= st.min) & (ids <= st.max)]
                if not len(want):
                    continue
                t = f.read_row_group(g, columns=COLS, use_threads=False)
                t = t.filter(np.isin(t["source_id"].to_numpy(), want))
                parts.append(np.column_stack([t["source_id"].to_numpy().astype(np.float64) * 0,
                    *(t[c].cast("double").to_numpy() if c != "rv_validity_flag" else t[c].cast("int8").cast("double").to_numpy() for c in COLS[1:])]))
                parts[-1] = np.rec.fromarrays([t["source_id"].to_numpy(), *parts[-1].T[1:]], names="id,valid,rv,err,t")
            z = np.concatenate(parts) if parts else np.empty(0, dtype=[("id", "i8")] + [(k, "f8") for k in ("valid", "rv", "err", "t")])
            np.save(dst + ".tmp.npy", np.asarray(z))
            os.replace(dst + ".tmp.npy", dst)
        done[0] += 1
        if done[0] % 50 == 0:
            print(done[0], "files", round(time.time() - t0), "s", flush=True)

    with ThreadPoolExecutor(8) as ex:
        list(ex.map(job, files))
    z = np.concatenate([np.load(f"{work}/{f}") for f in sorted(os.listdir(work))])
    z = z[np.isfinite(z["rv"]) & np.isfinite(z["err"])]
    z = z[np.lexsort((z["t"], z["id"]))]
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("source_id", "t", "rv", "err", "valid"))
        w.writerows((int(r["id"]), f"{r['t']:.7f}", f"{r['rv']:.5g}", f"{r['err']:.4g}", int(r["valid"])) for r in z)
    print("rows", len(z), "stars", len(np.unique(z["id"])), "of", len(ids))


if __name__ == "__main__":
    main()
