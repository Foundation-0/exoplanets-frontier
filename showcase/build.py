"""Build docs/index.html and docs/assets/ from the committed files in results/.

Standard library only. No network, no photometry, no new analysis: this script
reads published tables, checks their SHA-256 against the certificate, and lays
them out. Run from anywhere:  python3 showcase/build.py
"""
from __future__ import annotations
import csv, hashlib, json, re, shutil
from collections import Counter, OrderedDict
from html import escape as esc
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES, DOCS = ROOT / "results", ROOT / "docs"
REPO = "https://github.com/Foundation-0/exoplanets-frontier"
SNR_RULE, MES_GATE = 3.0, 9.5  # vetter.py blind_check_sector / vet_signal


def rows(name):
    """CSV rows, each with its 1-based line number so the page can link to it."""
    with open(RES / name, newline="") as fh:
        return [dict(r, _line=i) for i, r in enumerate(csv.DictReader(fh), start=2)]


def need(ok, msg):
    if not ok:
        raise SystemExit(f"build stopped: {msg}")


def num(x, nd=None):
    v = float(x)
    s = f"{v:,.{nd}f}" if nd is not None else f"{v:,.6f}".rstrip("0").rstrip(".")
    return s.replace("-", "\u2212")


def src(name, line=None, label=None):
    path = name if "/" in name or name.endswith((".md", ".py")) else f"results/{name}"
    url = f"{REPO}/blob/{COMMIT}/{path}" + (f"?plain=1#L{line}" if line else "")
    text = label or (f"{path.split('/')[-1]}, line {line}" if line else path)
    return f'<a href="{url}">{esc(text)}</a>'


# ---------------------------------------------------------------- inputs
COMMIT = (ROOT / "showcase" / "SOURCE_COMMIT").read_text().strip()
need(re.fullmatch(r"[0-9a-f]{40}", COMMIT), "showcase/SOURCE_COMMIT must hold a full commit hash")
cert = json.loads((RES / "convergence_certificates.json").read_text())
for name, want in cert["files_sha256"].items():
    need(hashlib.sha256((RES / name).read_bytes()).hexdigest() == want, f"{name} does not match its certificate")

bench = json.loads((RES / "benchmark_and_null.json").read_text())
blind, ttv = rows("blind_verification_s106_s107.csv"), {r["tic"]: r for r in rows("ttv_ephemeris_audit.csv")}
blend = {r["tic"]: r for r in rows("blend_localization.csv")}
hz, trig = rows("hz_issue5_audit.csv"), rows("discovery_triggers_vetted.csv")
spots, cat = rows("despotted_mdwarf_audit.csv"), rows("eumemic_gaia_dr4_readiness.csv")
queue = rows("platinum_followup_targets.csv")
catby = {}
for r in cat:
    catby.setdefault(r["tic"], r)

GATES = {  # token -> plain reading, from vetter.py
    "low_mes": "Signal strength {} is below the 9.5 gate",
    "low_sde": "Detection efficiency {} is below the 7.5 gate",
    "rp": "Radius {} Earth radii is outside the 0.45 to 8 gate, which excludes Jupiter-sized planets",
    "dur_ratio": "Dip lasts {} times the expected length, outside the 0.20 to 2.6 gate",
    "odd_even": "Odd and even dips differ by {} sigma, over the 2.8 gate",
    "inv_lc": "Turned upside down, the light curve still shows a signal of {}",
    "sec_ecl": "A second dip or bump of {} sigma appears elsewhere in the orbit",
    "sap_mismatch": "The raw and corrected light curves disagree on depth",
    "single_ev": "One event supplies more than 55% of the signal",
    "1_sector": "Seen in only one sector",
    "alias": "The period sits on a known spacecraft or daily alias",
    "cent": "The centre of light shifts by {}",
    "tpf": "The light is lost {} from the star",
    "wcs": "Position check returned {}",
    "ruwe": "Gaia fit quality (RUWE) {} suggests more than one star",
    "rv": "Gaia velocity error {} km/s is above the 5 km/s gate",
    "fpp": "False-positive score {} is above the gate",
    "sub_threshold": "No peak reached the 9.5 gate",
    "grazing_v": "The dip is V-shaped",
}


def gates(vetoes):
    out = []
    for tok in vetoes.split(";"):
        m = re.fullmatch(r"([a-z0-9_]+?)(?:\((.*)\))?", tok)
        need(m and m[1] in GATES, f"unknown veto token {tok!r}")
        val = re.sub(r"(Re|s)$", "", m[2] or "") if m[1] != "wcs" else m[2]
        val = re.sub(r"(\d)a$", r"\1 arcsec", val)
        out.append((tok, GATES[m[1]].format(val)))
    return out


# The summary line leads with the failed gate that says most about the source of the dip.
WORST = ["wcs", "tpf", "cent", "odd_even", "sec_ecl", "inv_lc", "ruwe", "dur_ratio", "rv", "sap_mismatch", "rp", "low_mes", "low_sde"]


def headline(vetoes):
    g = sorted(gates(vetoes), key=lambda x: next((i for i, w in enumerate(WORST) if x[0].split("(")[0] == w), 99))
    first = next((txt for tok, txt in g if not tok.startswith("wcs")), g[0][1])
    more = len(g) - 1
    return first + (f". {more} other gate{'s' if more > 1 else ''} failed." if more else ".")


# ---------------------------------------------------------------- ledger
GROUPS = OrderedDict([
    ("known", ("Known planet, recovered", "Published before this work. Used as a test with a known answer.")),
    ("candidate", ("Remaining candidate", "A repeating dip that has not been explained or confirmed. Not a planet claim.")),
    ("disputed", ("Likely false positive, disputed", "Flagged \u201clikely nearby FP\u201d upstream. The dip recurred; its source is unresolved.")),
    ("rejected", ("Rejected signal", "Failed the repository\u2019s screen, or came from a negative control.")),
    ("none", ("No signal found", "Searched after starspot removal. Nothing reached the detection gate.")),
])
BLIND_TEXT = {
    "CONFIRMED_ON_SCHEDULE": "a dip was measured at the predicted time",
    "MARGINAL_RECOVERY": "a weak or off-centre dip near the predicted time",
    "LOW_SNR_INCONCLUSIVE": "no clear dip, and not enough precision to rule one out",
    "DATA_GAP": "the spacecraft has no data at the predicted time",
    "TIMING_OFFSET_TTV": "the best dip is off the predicted time",
}
entries = OrderedDict()


def entry(tic, group, period=None):
    e = entries.setdefault(tic, {"tic": tic, "group": group, "P": period, "labels": [], "facts": [], "src": [], "figs": [], "why": "", "rank": 0})
    return e


def label(e, text):
    if text not in e["labels"]:
        e["labels"].append(text)


b = entry(str(bench["benchmark_tic"]), "known", bench["despotted_P_d"])
b["name"] = "TOI-540 b"
label(b, "recovered_within_0p1pct")
b["why"] = f"Blind search found {bench['despotted_P_d']} d; the published period is {bench['published_P_d']} d."
b["facts"] = [
    ("Published period", f"{bench['published_P_d']} d"),
    ("Recovered period", f"{bench['despotted_P_d']} d, signal strength {bench['despotted_MES']}"),
    ("Without starspot removal", f"The search locked on to {bench['naive_P_d']} d, the star\u2019s spot wave"),
    ("Authority", '<a href="https://ui.adsabs.harvard.edu/abs/2021AJ....161...23M/abstract">Ment et al. 2021, AJ 161, 23</a>'),
]
b["src"] = [src("benchmark_and_null.json"), src("CLAIMS.md", next(i for i, x in enumerate((ROOT / "CLAIMS.md").read_text().splitlines(), 1) if "`C-03`" in x), "CLAIMS.md, C-03")]
b["figs"] = ["benchmark_TOI540_despot.png"]

for r in blind:
    t, up = r["tic"], r["tier"].split("(")[0]
    e = entry(t, "disputed" if "FP" in up else "candidate", r["P_d"])
    e["tier"] = up
    label(e, r["verdict"])
    if r["verdict"] == "DATA_GAP":
        text = "<code>DATA_GAP</code>: " + BLIND_TEXT["DATA_GAP"]
    else:
        text = (f"<code>{r['verdict']}</code>: {BLIND_TEXT[r['verdict']]}. Signal-to-noise {num(r['snr'], 2)}; depth {num(r['obs_ppm'], 0)} "
                f"\u00b1 {num(r['err_ppm'], 0)} ppm against {num(r['pred_ppm'], 0)} predicted; best time offset {num(r['dt_min'], 0)} min")
        if abs(float(r["dt_min"])) >= 58:
            text += ", at the edge of the \u00b160 min window"
    e["facts"].append((f"Sector {r['sector']} test", text))
    e["src"].append(src("blind_verification_s106_s107.csv", r["_line"]))
    e.setdefault("blind", []).append(r)
    e["rank"] = max(e["rank"], float(r["snr"]))

for r in hz:
    t, control = r["tic"], "inverted_lightcurves" in r["src_files"]
    e = entry(t, "rejected" if control else "candidate", r["P_cand_d"])
    e.setdefault("hz", []).append(r)
    if control:
        need(r["src_files"] == "validation/inverted_lightcurves_vetted.csv", f"{t}: mixed control provenance")
        e["control"] = True
        label(e, "negative control")
    label(e, "survived_hz_planet=False")
    e["rank"] = max(e["rank"], float(r["despot_MES"]))
    lead = f"Eight-gate screen, {num(r['P_cand_d'], 3)} d"
    items = "".join(f"<li>{esc(txt)} <code>{esc(tok)}</code></li>" for tok, txt in gates(r["vetoes"]))
    e["facts"].append((lead, f"Did not pass. Signal strength {r['std_MES']} before starspot removal, {r['despot_MES']} after.<ul>{items}</ul>"))
    e["src"].append(src("hz_issue5_audit.csv", r["_line"]))
    if not control and t not in catby:
        need(False, f"{t} missing from catalogue")

for t, r in ttv.items():
    e = entries[t]
    label(e, r["class"])
    txt = (f"<code>{r['class']}</code>: refined period {num(r['P_ref_d'], 7)} d from {r['n_epochs_fit']} dips in {r['n_sec_used']} of {r['n_sec_avail']} sectors; "
           f"scatter {num(r['rms_lin_min'], 1)} min")
    if float(r["ttv_amp_min"]) > float(r["P_ref_d"]) * 1440:
        txt += f". The fitted timing wobble is {num(r['ttv_amp_min'], 0)} min, longer than the orbit itself, so it is not a usable measurement"
    e["facts"].append(("Timing, 2018 to 2026", txt))
    e["src"].append(src("ttv_ephemeris_audit.csv", r["_line"]))

for t, r in blend.items():
    if t not in entries:
        continue
    e = entries[t]
    label(e, r["verdict"])
    near = f"; nearest catalogued neighbour {r['closest_nb_sep_as']} arcsec away" if float(r["closest_nb_sep_as"]) > 0 else ""
    e["facts"].append(("Position check", f"<code>{r['verdict']}</code>: light lost {num(r['off_target_as'], 2)} \u00b1 {num(r['err_as'], 2)} arcsec from the star, {r['n_sec']} sector{'s' if r['n_sec'] != '1' else ''}{near}"))
    e["src"].append(src("blend_localization.csv", r["_line"]))

for r in trig:
    e = entry(r["tic"], "rejected", r["P_d"])
    label(e, r["tier"])
    e["rank"] = max(e["rank"], float(r["MES"]))
    g = gates(r["vetoes"])
    e["trig"] = r
    e["facts"].append(("Eight-gate screen", f"Rejected. Signal strength {r['MES']}, depth {num(r['depth_ppm'], 0)} ppm.<ul>" + "".join(f"<li>{esc(x)} <code>{esc(k)}</code></li>" for k, x in g) + "</ul>"))
    e["src"].append(src("discovery_triggers_vetted.csv", r["_line"]))
    e["why"] = headline(r["vetoes"])
for r in spots:
    need(r["passed"] == "False" and float(r["MES"]) < MES_GATE, f"{r['tic']}: cool-dwarf row now passes; page text must be revised")
    e = entry(r["tic"], "none")
    label(e, r["vetoes"])
    e["rank"] = e["rank"] or float(r["MES"])
    e["facts"].append(("Search after starspot removal", f"<code>sub_threshold</code>: strongest leftover peak {r['MES']}, below the 9.5 gate. Star turns every {num(r['p_rot_d'], 2)} d"))
    e["src"].append(src("despotted_mdwarf_audit.csv", r["_line"]))
    e["why"] = e["why"] or f"Strongest leftover peak {r['MES']}; the gate is 9.5."
# TIC 31281821 is a rejected trigger with its own position check.
r, e = blend["31281821"], entries["31281821"]
label(e, r["verdict"])
e["facts"].append(("Position check", f"<code>{r['verdict']}</code>: light lost {r['off_target_as']} \u00b1 {r['err_as']} arcsec from the star"))
e["src"].append(src("blend_localization.csv", r["_line"]))
e["why"] = f"The light is lost {r['off_target_as']} arcsec away, near a neighbouring star."


def why(e):
    """One line: what currently stops this from being more than a candidate."""
    if e["why"]:
        return e["why"]
    if e.get("control"):
        return "An upside-down light curve that leaked into the lead list. The screen rejected it."
    t, out = e["tic"], []
    if e["group"] == "disputed":
        r = blend[t]
        return (f"Dip recurred, but a neighbour {r['closest_nb_sep_as']} arcsec away cannot be separated." if "UNRESOLVED" in r["verdict"]
                else f"Dip recurred, but the light is lost {r['off_target_as']} arcsec from the star.")
    if "hz" in e:
        return headline(e["hz"][0]["vetoes"])
    if t in blend and blend[t]["verdict"] == "OFFSET_MARGINAL":
        return f"The light is lost {blend[t]['off_target_as']} arcsec from the star."
    if t in blend and "UNRESOLVED" in blend[t]["verdict"]:
        return f"A neighbour {blend[t]['closest_nb_sep_as']} arcsec away cannot be separated, and the timing is unsettled."
    v = {r["verdict"] for r in e["blind"]}
    if "CONFIRMED_ON_SCHEDULE" in v:
        return "Dip recurred on schedule. No position check is published for this star."
    if v == {"DATA_GAP"}:
        return "No data at the predicted time, so the test could not run."
    if "MARGINAL_RECOVERY" in v:
        return "Only a marginal dip at the predicted time."
    return "No clear dip at the predicted time."


for e in entries.values():
    e["why"] = why(e)
    for p in sorted((RES / "figures").glob(f"*TIC{e['tic']}*.png")):
        e["figs"].append(p.name)
    c = catby.get(e["tic"])
    if c:
        e["facts"].append(("Catalogue entry", f"Upstream tier <code>{esc(c['upstream_tier'] or 'none')}</code>, follow-up class <code>{c['dr4_class']}</code>. "
                           f"Estimated {num(c['Rp_Re'], 1)} Earth radii and {num(c['Teq_K'], 0)} K if the dip is a planet on this star"))
        e["src"].append(src("eumemic_gaia_dr4_readiness.csv", c["_line"]))

order = list(GROUPS)
ledger = sorted(entries.values(), key=lambda e: (order.index(e["group"]), -e["rank"], int(e["tic"])))
counts = Counter(e["group"] for e in ledger)
need(counts["known"] == 1, "exactly one benchmark planet expected")

ICON = {
    "known": '<circle cx="10" cy="10" r="6.5" fill="currentColor"/>',
    "candidate": '<circle cx="10" cy="10" r="6" fill="none" stroke="currentColor" stroke-width="2.6"/>',
    "disputed": '<circle cx="10" cy="10" r="6" fill="none" stroke="currentColor" stroke-width="2.6" stroke-dasharray="4.2 2.1"/>',
    "rejected": '<path d="M4.5 4.5l11 11M15.5 4.5l-11 11" stroke="currentColor" stroke-width="2.6" stroke-linecap="round"/>',
    "none": '<path d="M4 10h12" stroke="currentColor" stroke-width="2.6" stroke-linecap="round"/>',
}


def icon(g):
    return f'<svg class="mark mark-{g}" viewBox="0 0 20 20" width="20" height="20" aria-hidden="true">{ICON[g]}</svg>'


FIG_ALT = {
    "benchmark": "Three panels: raw brightness dominated by a spot wave, the same data after spot removal, and the data folded on 1.23913 days showing a shallow dip at the centre.",
    "converge": "Three panels: dip timing against the predicted schedule, brightness folded on the refined period, and a pixel image of where the light is lost.",
    "hz": "Three panels: brightness before spot removal, brightness after, and the data folded on the tested period.",
    "ttv": "Dip timing against the predicted schedule, and brightness folded on the refined period.",
}


def figure(name, tic):
    kind = name.split("_")[0]
    note = " The timing panel is blank in the published file." if kind == "converge" and tic not in ttv else ""
    w, h = png_size(RES / "figures" / name)
    shutil.copyfile(RES / "figures" / name, DOCS / "assets/figures" / name)
    return (f'<figure><a href="assets/figures/{name}"><img src="assets/figures/{name}" width="{w}" height="{h}" loading="lazy" alt="TIC {tic}. {FIG_ALT[kind]}"></a>'
            f'<figcaption>{src("results/figures/" + name, label=name)}, as published. Brightness in parts per million.{note}</figcaption></figure>')


def png_size(p):
    d = p.read_bytes()[16:24]
    return int.from_bytes(d[:4], "big"), int.from_bytes(d[4:], "big")


for old in (DOCS / "assets/figures").glob("*.png"):
    old.unlink()


def ledger_html():
    out = []
    for e in ledger:
        g, t = e["group"], e["tic"]
        name = f'<b>TIC {t}</b>' + (f' <span class="alias">{e["name"]}</span>' if e.get("name") else "")
        per = f'{num(e["P"], 3)} d' if e["P"] and len(e.get("hz", [])) < 2 else (" and ".join(num(r["P_cand_d"], 3) for r in e["hz"]) + " d" if e.get("hz") else "no period")
        labels = "".join(f"<code>{esc(x)}</code>" for x in e["labels"])
        facts = "".join(f"<div><dt>{k}</dt><dd>{v}</dd></div>" for k, v in e["facts"])
        figs = "".join(figure(f, t) for f in e["figs"])
        out.append(
            f'<details class="obj" id="tic-{t}" data-group="{g}" data-tic="{t}"><summary>'
            f'<span class="c-id">{icon(g)}<span>{name}<small>{per}</small></span></span>'
            f'<span class="c-why"><span class="vh">{GROUPS[g][0]}. </span>{esc(e["why"])}</span>'
            f'<span class="c-lab">{labels}</span></summary>'
            f'<div class="body"><dl>{facts}</dl>{figs}<p class="srcs"><b>Source rows</b> {" ".join(dict.fromkeys(e["src"]))}</p></div></details>')
    return "\n".join(out)


def filters_html():
    btn = []
    for g, (nm, d) in GROUPS.items():
        btn.append(f'<button type="button" data-filter="{g}" aria-pressed="false">{icon(g)}<span class="n">{counts[g]}</span><span class="t">{nm}</span><span class="d">{d}</span></button>')
    return "\n".join(btn)


# ---------------------------------------------------------------- blind-test chart (static SVG, one per width)
need(all(float(r["snr"]) < 22 for r in blind), "chart range")
tested = [r for r in blind if r["verdict"] != "DATA_GAP"]
passed = [r for r in blind if r["verdict"] == "CONFIRMED_ON_SCHEDULE"]
need(all(float(r["snr"]) >= SNR_RULE for r in passed), "pass rule changed")


def blind_svg(W, cls):
    lo, hi, pad = -9, 23, 14
    sx = lambda v: pad + (v - lo) / (hi - lo) * (W - 2 * pad)
    unit = sx(1) - sx(0)
    rad = min(unit * 0.42, 9.5)
    step = rad * 2 + 2.5
    tallest = max(Counter(float(r["snr"]) // 1 for r in tested).values())
    base = 48 + step * tallest
    H = base + 46
    bins, dots = {}, []
    for r in sorted(tested, key=lambda r: (r["verdict"] != "CONFIRMED_ON_SCHEDULE", r["tic"])):
        k = int(float(r["snr"]) // 1)
        i = bins.get(k, 0)
        bins[k] = i + 1
        x, y = sx(k + 0.5), base - rad - 3 - i * step
        ok, fp = r["verdict"] == "CONFIRMED_ON_SCHEDULE", "FP" in r["tier"]
        tip = f"TIC {r['tic']}, sector {r['sector']}|{r['verdict']}|Signal-to-noise {num(r['snr'], 2)}"
        dots.append(f'<a href="#tic-{r["tic"]}" data-tip="{tip}" aria-label="{tip.replace("|", ", ")}"><circle class="hit" cx="{x:.1f}" cy="{y:.1f}" r="{max(rad + 1.2, 5):.1f}"/>'
                    f'<circle class="{"pass" if ok else "nopass"}{" fp" if fp else ""}" cx="{x:.1f}" cy="{y:.1f}" r="{rad if ok else rad - 1:.1f}"/></a>')
    ticks = "".join(f'<text x="{sx(v):.1f}" y="{base + 20:.1f}" text-anchor="middle">{num(v, 0)}</text><path class="tick" d="M{sx(v):.1f} {base}v5"/>' for v in (-5, 0, 5, 10, 15, 20))
    top = max(tested, key=lambda r: float(r["snr"]))
    lx = sx(int(float(top["snr"])) + 0.5)
    lab = f'<text class="ann" x="{min(lx, W - pad):.1f}" y="{base - step - 10:.1f}" text-anchor="end">TIC {top["tic"]}</text>' if W > 500 else ""
    return (f'<svg class="{cls}" viewBox="0 0 {W} {H:.0f}" role="group" aria-label="Dot plot of signal-to-noise for {len(tested)} tests">'
            f'<path class="axis" d="M{pad} {base}H{W - pad}"/>{ticks}'
            f'<path class="rule" d="M{sx(3):.1f} 24V{base}"/><text class="rulet" x="{sx(3) + 7:.1f}" y="34">3.0 and above can pass</text>'
            f'{"".join(dots)}{lab}<text x="{W / 2:.0f}" y="{H - 5:.0f}" text-anchor="middle">Signal-to-noise at the predicted time</text></svg>')


# ---------------------------------------------------------------- star field data
tiers = sorted({r["upstream_tier"] or "none" for r in cat})
classes = sorted({r["dr4_class"] for r in cat})
qkeys = {(r["tic"], r["P_d"]) for r in queue}
inled = {e["tic"] for e in ledger}
blind_t = {r["tic"] for r in blind}
sky = {"source": f"results/eumemic_gaia_dr4_readiness.csv at {COMMIT[:7]}", "tiers": tiers, "classes": classes,
       "cols": ["tic", "ra", "dec", "tmag", "period_d", "depth_ppm", "tier", "class", "flags"],
       "rows": [[int(r["tic"]), round(float(r["ra_2026"]), 3), round(float(r["dec_2026"]), 3), float(r["Tmag"]), float(r["P_d"]), float(r["depth_ppm"]),
                 tiers.index(r["upstream_tier"] or "none"), classes.index(r["dr4_class"]),
                 (1 if "FP" in r["upstream_tier"] else 0) | (2 if (r["tic"], r["P_d"]) in qkeys else 0) | (4 if r["tic"] in blind_t else 0) | (8 if r["tic"] in inled else 0)] for r in cat]}
need(all(0 <= r[1] < 360 and -90 <= r[2] <= 90 for r in sky["rows"]), "catalogue row without coordinates")
n_fp, n_q = sum(r[8] & 1 for r in sky["rows"]), sum(r[8] & 2 for r in sky["rows"]) // 2
need(n_q == len(queue) and len(cat) == cert["catalog_total"], "catalogue counts")
need({r["ruwe"] for r in queue} == {"1.0"} and {r["nss"] for r in queue} == {"0"}, "RUWE text on the page must be revised")
(DOCS / "assets/sky.json").write_text(json.dumps(sky, separators=(",", ":")) + "\n")

# ---------------------------------------------------------------- claims: exact status lines from CLAIMS.md
claims_md = (ROOT / "CLAIMS.md").read_text().splitlines()
status, cline = {}, {}
for i, ln in enumerate(claims_md, start=1):
    m = re.match(r"###\s+`?(C-\d\d)`?", ln)
    if m:
        cur = m[1]; cline[cur] = i
    if ln.startswith("- **Status**:"):
        status[cur] = re.sub(r"\s*\((?:results/|`results/|live ).*$", "", ln.split(":", 1)[1].strip())
sib = {r["tic"]: r for r in rows("sibling_residual_search.csv")}
need(sib["332644900"]["sib_P_d"] == "-1.0" and ttv["166848769"]["P_ref_d"] == "7.6568169", "C-04/C-05 text must be revised")
need(min(float(r["snr"]) for r in passed) == 3.05 and blend["253923533"]["closest_nb_sep_as"] == "3.25", "C-01/C-06 text must be revised")
need(list(status) == [f"C-0{i}" for i in range(1, 9)], "claims ledger changed; review the page text")
quoted = {"C-03": ("benchmark_and_null.json", "6c2a1823"), "C-04": ("ttv_ephemeris_audit.csv", "a81f7b1c"), "C-06": ("blend_localization.csv", "7f735d0b")}
for c, (f, pre) in quoted.items():
    need(pre in "\n".join(claims_md) and not cert["files_sha256"][f].startswith(pre), f"{c} hash text must be revised")

vals = {
    "COMMIT": COMMIT, "COMMIT7": COMMIT[:7], "REPO": REPO,
    "N_CAT": num(len(cat), 0), "N_CATSTARS": num(len({r["tic"] for r in cat}), 0), "N_FP": num(n_fp, 0), "N_Q": num(n_q, 0),
    "N_QSTARS": num(len({r["tic"] for r in queue}), 0), "N_LEDGER": str(len(ledger)),
    "N_BLINDSTARS": str(len(blind_t)), "N_BLIND": str(len(blind)), "N_TESTED": str(len(tested)), "N_PASS": str(len(passed)),
    "N_PASSSTARS": str(len({r["tic"] for r in passed})), "N_TRIG": str(len(trig)), "N_SPOTS": str(len(spots)), "N_CERT": str(len(cert["files_sha256"])),
    "SPOTS_MAX": str(max(float(r["MES"]) for r in spots)), "S_MAX": str(cert["s_max"]),
    "LEDGER": ledger_html(), "FILTERS": filters_html(),
    "BLIND_WIDE": blind_svg(1000, "wide"), "BLIND_NARROW": blind_svg(350, "narrow"),
    "FIG_BENCH": figure("benchmark_TOI540_despot.png", "200322593"), "FIG_CTRL": figure("hz_TIC181015118_P25d.png", "181015118"),
    "CERTLIST": "".join(f"<tr><td>{src("results/" + n)}</td><td><code>{h[:16]}\u2026</code></td></tr>" for n, h in cert["files_sha256"].items() if not n.startswith("figures/")),
    **{f"B_{k}": str(v) for k, v in bench.items()},
    **{f"ST_{k[2:]}": "".join(f"<code>{x}</code>" for x in re.findall(r"VERIFIED|FALSIFIED|CONJECTURE|KNOWN", v)) for k, v in status.items()},
    **{f"CL_{k[2:]}": src("CLAIMS.md", v, k) for k, v in cline.items()},
    **{f"I_{g}": icon(g) for g in GROUPS},
}
html = (ROOT / "showcase/template.html").read_text()
html = re.sub(r"\{\{(\w+)\}\}", lambda m: vals[m[1]], html)
need("{{" not in html, "unfilled placeholder")
(DOCS / "index.html").write_text(html)
print(f"docs/index.html: {len(html) / 1024:.0f} KB; ledger {dict(counts)}; catalogue {len(cat)} rows, {n_fp} likely FP, {n_q} queued")
