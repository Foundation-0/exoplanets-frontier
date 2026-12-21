"""TIC rows of every star in the three samples, from MAST. Usage: tic.py INPUT_DIR EUMEMIC_DIR   -> INPUT_DIR/tic.csv"""
import csv, glob, json, sys, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
D, EUM = sys.argv[1:3]
C = ["ID", "GAIA", "ra", "dec", "Tmag", "mass", "e_mass", "rad", "Teff", "logg", "lumclass"]
ids = {int(r["tid"]) for r in csv.DictReader(open(f"{D}/toi.csv"))}
ids |= {int(r["tic_id"][4:].split()[0]) for r in csv.DictReader(open(f"{D}/pscp.csv")) if r["tic_id"].startswith("TIC ")}
for f in glob.glob(f"{EUM}/results_public/candidates*.csv"):
    ids |= {int(float(r["TIC"])) for r in csv.DictReader(open(f))}
ids = sorted(ids)


def get(chunk):
    q = {"service": "Mast.Catalogs.Filtered.Tic", "format": "json", "pagesize": 2000, "page": 1,
         "params": {"columns": ",".join(C), "filters": [{"paramName": "ID", "values": [str(i) for i in chunk]}]}}
    for k in range(4):
        try:
            d = urllib.parse.urlencode({"request": json.dumps(q)}).encode()
            return json.loads(urllib.request.urlopen("https://mast.stsci.edu/api/v0/invoke", d, timeout=30).read())["data"]
        except Exception as e:
            err = e
    raise SystemExit(f"MAST failed: {err}")


with ThreadPoolExecutor(4) as ex:              # 100 stars a call; 500 time out
    rows = [x for l in ex.map(get, [ids[i:i + 100] for i in range(0, len(ids), 100)]) for x in l]
w = csv.DictWriter(open(f"{D}/tic.csv", "w"), C, extrasaction="ignore")
w.writeheader(); w.writerows(rows)
print(len(ids), "asked,", len(rows), "found")
