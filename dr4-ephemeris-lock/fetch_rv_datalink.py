"""Download Gaia DR4 epoch velocities. Usage: fetch_rv.py TARGETS.csv OUT_DIR [MAX_BATCHES]. Resumes where it stopped.

Four requests at a time, below the archive's limit of five. Each batch is stored as one compact CSV with the columns
source_id, t (BJD TCB - 2455197.5), rv, err, valid.
"""
import csv, io, os, sys, time, urllib.parse, urllib.request, zipfile
from concurrent.futures import ThreadPoolExecutor

URL = "https://gea.esac.esa.int/data-server/data"
BATCH = 8


def get(ids):
    q = urllib.parse.urlencode({"RETRIEVAL_TYPE": "EPOCH_PARAMETERS_RVS_SINGLE", "RELEASE": "Gaia DR4", "FORMAT": "csv",
                                "DATA_STRUCTURE": "DATAMODEL_STANDARD", "ID": ",".join("Gaia DR4 " + i for i in ids)})
    for k in range(6):
        try:
            body = urllib.request.urlopen(urllib.request.Request(URL, q.encode()), timeout=240).read()
            if not body:
                return []
            z = zipfile.ZipFile(io.BytesIO(body))
            rows = []
            for n in z.namelist():
                for r in csv.DictReader(io.TextIOWrapper(z.open(n))):
                    if r["radial_velocity"] and r["radial_velocity_error"]:
                        rows.append((r["source_id"], r["obs_time_rv"], r["radial_velocity"], r["radial_velocity_error"],
                                     int(r["rv_validity_flag"].lower() == "true")))
            return rows
        except Exception as e:
            print("retry", k, repr(e)[:120], file=sys.stderr)
            time.sleep(5 * (k + 1))
    return None


def main():
    src, out = sys.argv[1:3]
    os.makedirs(out, exist_ok=True)
    ids = sorted({r["source_id"] for r in csv.DictReader(open(src)) if r["source_id"] and r["external_apparent_grvs"]
                  and float(r["external_apparent_grvs"]) <= 14 and r["phase_err"] and float(r["phase_err"]) <= 0.1}, key=int)
    todo = [(i, ids[i:i + BATCH]) for i in range(0, len(ids), BATCH) if not os.path.exists(f"{out}/b{i:06d}.csv")]
    if len(sys.argv) > 3:
        todo = todo[:int(sys.argv[3])]
    print(len(ids), "stars,", len(todo), "batches to do", flush=True)

    def job(x):
        t0 = time.time()
        rows = get(x[1])
        if rows is None:
            return print("FAILED batch", x[0], flush=True)
        tmp = f"{out}/b{x[0]:06d}.tmp"
        with open(tmp, "w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(("source_id", "t", "rv", "err", "valid"))
            w.writerows(rows)
        os.replace(tmp, tmp[:-3] + "csv")
        print(x[0], len({r[0] for r in rows}), "stars", len(rows), "rows", round(time.time() - t0), "s", flush=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(job, todo))


if __name__ == "__main__":
    main()
