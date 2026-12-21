"""Run an ADQL file on the Gaia archive. Usage: tap.py QUERY.adql OUT.csv [TABLE=UPLOAD.vot]
Anonymous jobs are cut off at about 60 s. When that happens to a query with an uploaded list, the list is halved and both
halves are run, down to 1/16. That is only right for queries that treat each uploaded row by itself, as those in queries/ do."""
import re, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
URL = "https://gea.esac.esa.int/tap-server/tap/async"


def job(query, name=None, vot=None, wait=300):
    """Returns (phase, result bytes or error text)."""
    d = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=query)
    head = {}
    if vot:
        b = "XbndX"
        d["UPLOAD"] = f"{name},param:{name}"
        body = "".join(f'--{b}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n{v}\r\n' for k, v in d.items())
        body += f'--{b}\r\nContent-Disposition: form-data; name="{name}"; filename="{name}.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n{vot}\r\n--{b}--\r\n'
        data, head = body.encode(), {"Content-Type": f"multipart/form-data; boundary={b}"}
    else:
        data = urllib.parse.urlencode(d).encode()
    get = lambda u, t: urllib.request.urlopen(u, timeout=t).read()
    for k in range(8):
        try:
            url = urllib.request.urlopen(urllib.request.Request(URL, data, head), timeout=60).geturl()
            break
        except OSError as e:
            print("submit failed, again:", e, file=sys.stderr)
            time.sleep(5 + 5 * k)
    else:
        raise SystemExit("could not submit")
    t0, phase = time.time(), "?"
    while time.time() - t0 < wait and phase not in ("COMPLETED", "ERROR", "ABORTED"):
        time.sleep(2)
        try:
            phase = get(url + "/phase", 30).decode().strip()
        except OSError:
            pass
    print(url.split("/")[-1], phase, round(time.time() - t0), "s", file=sys.stderr)
    if phase == "COMPLETED":
        return phase, get(url + "/results/result", 300)
    return phase, re.sub("<[^>]+>", " ", get(url + "/error", 30).decode())[-600:] if phase == "ERROR" else ""


def run(query, name=None, vot=None, depth=0):
    phase, out = job(query, name, vot)
    if phase == "COMPLETED":
        return out
    rows = re.findall("<TR>.*?</TR>", vot, re.S) if vot else []
    if phase != "ABORTED" or depth == 4 or len(rows) < 2:
        raise SystemExit(f"{phase}: {out}")
    a, z, m = vot.index("<TR>"), vot.rindex("</TR>") + 5, len(rows) // 2
    with ThreadPoolExecutor(2) as ex:
        x, y = ex.map(lambda r: run(query, name, vot[:a] + "".join(r) + vot[z:], depth + 1), (rows[:m], rows[m:]))
    return x.rstrip(b"\n") + b"\n" + y.split(b"\n", 1)[1]


if __name__ == "__main__":
    name, path = sys.argv[3].split("=", 1) if len(sys.argv) > 3 else (None, None)
    data = run(open(sys.argv[1]).read(), name, open(path).read() if path else None)
    open(sys.argv[2], "wb").write(data)
