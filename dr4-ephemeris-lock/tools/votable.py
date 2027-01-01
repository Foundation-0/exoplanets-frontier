"""Write the id lists that queries/*.adql join on. Usage: votable.py INPUT_DIR   -> INPUT_DIR/tap/{dr2,dr3,tg}.vot"""
import csv, os, sys


def vot(path, name, values):
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t">'
                f'<FIELD name="{name}" datatype="long"/><DATA><TABLEDATA>')
        f.writelines(f"<TR><TD>{x}</TD></TR>" for x in values)
        f.write("</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>")


if __name__ == "__main__":
    D = sys.argv[1]
    pscp = list(csv.DictReader(open(f"{D}/pscp.csv")))
    last = lambda x: x.split()[-1] if x.split() and x.split()[-1].isdigit() else None
    s = {r["GAIA"] for r in csv.DictReader(open(f"{D}/tic.csv")) if r["GAIA"].isdigit()} | {last(r["gaia_dr2_id"]) for r in pscp}
    vot(f"{D}/tap/dr2.vot", "id", sorted(s - {None}))
    vot(f"{D}/tap/dr3.vot", "id", sorted({last(r["gaia_dr3_id"]) for r in pscp} - {None}))
    if os.path.exists("results/targets.csv"):
        vot(f"{D}/tap/tg.vot", "source_id", sorted({r["source_id"] for r in csv.DictReader(open("results/targets.csv")) if r["source_id"]}))
