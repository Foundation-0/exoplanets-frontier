"""DR4 eclipsing binaries within about 105 arcsec of a target. Usage: near_ebs.py WORK_DIR   (needs numpy, scipy, pyarrow, healpy)
Downloads the whole table (2,392,500 rows, 386 MB), because cone joins hit the archive's 60 s limit. Positions come from the
HEALPix number in source_id. First run writes WORK_DIR/eb.vot; run queries/eb_positions.adql with it
(tools/tap.py queries/eb_positions.adql WORK_DIR/ebp.csv eb=WORK_DIR/eb.vot); a second run writes results/dr4_ebs_near_targets.csv."""
import csv, glob, os, sys, urllib.request
from concurrent.futures import ThreadPoolExecutor
import healpy, numpy as np, pyarrow as pa, pyarrow.parquet as pq
from scipy.spatial import cKDTree
from votable import vot
W = sys.argv[1]
B = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariEclipsingBinary/"
C = ["source_id", "frequency", "frequency_error", "reference_time", "derived_primary_ecl_phase", "derived_primary_ecl_depth",
     "derived_secondary_ecl_phase", "derived_secondary_ecl_depth", "global_ranking"]
os.makedirs(f"{W}/eb", exist_ok=True)


def get(x):
    p = f"{W}/eb/" + x[0].split("/")[-1]
    if not (os.path.exists(p) and os.path.getsize(p) == int(x[1])):
        open(p, "wb").write(urllib.request.urlopen(B + x[0][2:], timeout=100).read())
    assert os.path.getsize(p) == int(x[1])


names = [l.split() for l in urllib.request.urlopen(B + "_data_file_sizes.txt", timeout=60).read().decode().splitlines() if ".parquet" in l]
with ThreadPoolExecutor(6) as ex:
    list(ex.map(get, names))
t = pa.concat_tables([pq.read_table(f, columns=C) for f in sorted(glob.glob(f"{W}/eb/*.parquet"))])
s = t["source_id"].to_numpy()
tree = cKDTree(np.array(healpy.pix2vec(4096, s >> 35, nest=True)).T)
tg = {r["source_id"]: (float(r["ra"]), float(r["dec"])) for r in csv.DictReader(open("results/targets.csv")) if r["source_id"]}
a, d = np.radians(np.array(list(tg.values()))).T
near = tree.query_ball_point(np.column_stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]), np.radians(105 / 3600))
sel = sorted({i for l in near for i in l})
print(len(s), "eclipsing binaries,", len(sel), "near a target")
vot(f"{W}/eb.vot", "source_id", [int(s[i]) for i in sel])
if os.path.exists(f"{W}/ebp.csv"):
    pos = {int(r["source_id"]): r for r in csv.DictReader(open(f"{W}/ebp.csv"))}
    w = csv.writer(open("results/dr4_ebs_near_targets.csv", "w"), lineterminator="\n")
    w.writerow(C + ["ra", "dec", "gmag"])
    for r in t.take(sel).to_pylist():
        if r["source_id"] in pos:
            p = pos[r["source_id"]]
            w.writerow(["" if r[c] is None else r[c] for c in C] + [p["ra"], p["dec"], p["phot_g_mean_mag"]])
