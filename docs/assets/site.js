(function () {
  "use strict";
  var $ = function (id) { return document.getElementById(id); }, root = document.documentElement;
  var calm = matchMedia("(prefers-reduced-motion: reduce)").matches, dark = matchMedia("(prefers-color-scheme: dark)");

  /* ---- theme ---- */
  var tb = $("theme");
  function isDark() { return root.dataset.theme ? root.dataset.theme === "dark" : dark.matches; }
  function themeLabel() { tb.textContent = isDark() ? "Light plate" : "Dark plate"; }
  tb.hidden = false; themeLabel();
  tb.addEventListener("click", function () {
    root.dataset.theme = isDark() ? "light" : "dark";
    try { localStorage.setItem("ef-theme", root.dataset.theme); } catch (e) {}
    themeLabel(); redraw();
  });
  dark.addEventListener("change", function () { themeLabel(); redraw(); });

  function el(tag, text, cls) { var n = document.createElement(tag); if (text != null) n.textContent = text; if (cls) n.className = cls; return n; }
  function showTip(tip, box, x, y, lines) {
    tip.replaceChildren.apply(tip, lines.map(function (t, i) { return el(i ? "span" : "b", t); }));
    tip.hidden = false;
    var w = tip.offsetWidth, h = tip.offsetHeight;
    tip.style.left = Math.max(0, Math.min(x - w / 2, box.clientWidth - w)) + "px";
    tip.style.top = (y - h - 16 < 0 ? y + 18 : y - h - 16) + "px";
  }

  /* ---- star field ---- */
  var data = null, layer = "all", picked = -1, expo = 1, pts = { north: [], south: [] };
  var plates = $("plates"), tip = $("tip");
  var NOTE = {
    all: "Bigger dots are brighter stars. The dashed line is the ecliptic, the Sun’s path across the sky.",
    fp: "The upstream catalogue calls these “likely nearby FP”: the dip probably belongs to a neighbouring star.",
    queue: "Low-blend entries listed for follow-up. Their check for hidden companion stars is unreliable; see claim C-08.",
    blind: "Ringed stars were chosen for the test in sectors 106 and 107. Two rings are teal: those dips are flagged likely false positives."
  };
  function redraw() {
    if (!data) return;
    ["north", "south"].forEach(function (n) { pts[n] = Sky.draw($(n), data, { south: n === "south", layer: layer, picked: picked, exposure: expo }); });
  }
  function f(n, d) { return n.toLocaleString("en-GB", { maximumFractionDigits: d }); }
  function dip(r) { return f(r[5] / 1e4, r[5] < 1000 ? 3 : 2) + "% of its light"; }
  function pick(i, quiet) {
    picked = i; var r = data.rows[i], out = $("readout"), dl = el("dl");
    var twins = data.rows.filter(function (x) { return x[0] === r[0]; });
    out.replaceChildren(el("h2", "TIC " + r[0]));
    [["Dims by", dip(r)], ["Repeats every", twins.map(function (x) { return f(x[4], 3); }).join(" and ") + " days"],
     ["Upstream tier", data.tiers[r[6]]], ["Follow-up class", data.classes[r[7]]]].forEach(function (p, j) {
      var d = el("div"); d.append(el("dt", p[0])); var dd = el("dd"); dd.append(j > 1 ? el("code", p[1]) : p[1]); d.append(dd); dl.append(d);
    });
    out.append(dl);
    if (r[8] & 8) { var a = el("a", "See its ledger entry"); a.href = "#tic-" + r[0]; out.append(a); }
    else out.append(el("p", "Indexed only. Not tested one by one in this repository.", "ref"));
    out.append(el("p", "The dark spot is to scale for a single dark disc.", "ref"));
    $("shade").setAttribute("r", (48 * Math.sqrt(r[5] / 1e6)).toFixed(2));
    $("disc").setAttribute("aria-label", "The dark spot covers " + f(r[5] / 1e4, 3) + "% of the star, drawn to scale.");
    redraw();
    if (quiet) return;
    var n = r[2] < 0 ? "south" : "north", q = pts[n].find(function (p) { return p.i === i; }); if (q) tipFor(n, q);
  }
  function tipFor(n, q) {
    var c = $(n), a = c.getBoundingClientRect(), b = plates.getBoundingClientRect();
    showTip(tip, plates, a.left - b.left + q.x, a.top - b.top + q.y, ["TIC " + q.r[0], "Dims by " + dip(q.r), "Every " + f(q.r[4], 2) + " days"]);
  }
  function near(n, ev, lim) {
    var b = $(n).getBoundingClientRect(), x = ev.clientX - b.left, y = ev.clientY - b.top, best = null, bd = lim * lim;
    pts[n].forEach(function (q) { var d = (q.x - x) * (q.x - x) + (q.y - y) * (q.y - y); if (d < bd) { bd = d; best = q; } });
    return best;
  }
  ["north", "south"].forEach(function (n) {
    var c = $(n);
    c.addEventListener("pointermove", function (ev) {
      if (ev.pointerType === "touch") return;
      var q = near(n, ev, 12); c.style.cursor = q ? "pointer" : ""; if (q) tipFor(n, q); else tip.hidden = true;
    });
    c.addEventListener("pointerleave", function (ev) { if (ev.pointerType !== "touch") tip.hidden = true; });
    c.addEventListener("click", function (ev) { var q = near(n, ev, ev.pointerType === "touch" ? 26 : 12); if (q) pick(q.i); else tip.hidden = true; });
  });
  $("layers").addEventListener("click", function (ev) {
    var b = ev.target.closest("button"); if (!b) return;
    layer = b.dataset.layer; expo = 1; tip.hidden = true;
    this.querySelectorAll("button").forEach(function (x) { x.setAttribute("aria-pressed", x === b); });
    $("layernote").textContent = NOTE[layer]; redraw();
  });
  $("find").addEventListener("submit", function (ev) {
    ev.preventDefault();
    var v = $("tic").value.replace(/\D/g, ""), i = data ? data.rows.findIndex(function (r) { return String(r[0]) === v; }) : -1;
    if (i >= 0) return pick(i);
    var e = document.getElementById("tic-" + v), out = $("readout");
    tip.hidden = true; picked = -1; $("shade").setAttribute("r", 0); $("disc").setAttribute("aria-label", "No star selected."); redraw();
    out.replaceChildren(el("h2", v ? "TIC " + v : "No number entered"), el("p", !v ? "Type the digits of a TIC number." : e ? "Not in the mapped catalogue, but it is in the ledger." : "Not in this catalogue."));
    if (v && e) { var a = el("a", "See its ledger entry"); a.href = "#tic-" + v; out.append(a); }
  });
  fetch("assets/sky.json").then(function (r) { if (!r.ok) throw new Error(r.status); return r.json(); }).then(function (d) {
    data = d; $("layers").hidden = false; $("pick").hidden = false;
    pick(d.rows.findIndex(function (r) { return r[0] === 224279805; }), true);
    if (document.fonts && document.fonts.ready) document.fonts.ready.then(redraw);
    new ResizeObserver(function () { tip.hidden = true; redraw(); }).observe(plates);
    if (calm) return;
    var t0 = null; expo = 0;
    requestAnimationFrame(function step(t) {
      if (layer !== "all") return;
      t0 = t0 || t; expo = Math.min(1, (t - t0) / 1500); redraw(); if (expo < 1) requestAnimationFrame(step);
    });
  }).catch(function () { plates.append(el("p", "The map data did not load. The ledger below is complete without it.", "nojs")); });

  /* ---- ledger ---- */
  var objs = Array.from(document.querySelectorAll(".obj")), group = null, q = $("q");
  function apply() {
    var n = 0, v = q.value.replace(/\D/g, "");
    objs.forEach(function (o) { var ok = (!group || o.dataset.group === group) && (!v || o.dataset.tic.indexOf(v) >= 0); o.hidden = !ok; if (ok) n++; });
    document.querySelectorAll("#filters button").forEach(function (b) { b.setAttribute("aria-pressed", b.dataset.filter === group); });
    $("count").textContent = "Showing " + n + " of " + objs.length + " stars";
    $("empty").hidden = n > 0; $("showall").hidden = !group && !v;
  }
  $("bar").hidden = false; $("filters").classList.add("live");
  $("filters").addEventListener("click", function (ev) { var b = ev.target.closest("button"); if (!b) return; group = group === b.dataset.filter ? null : b.dataset.filter; apply(); });
  q.addEventListener("input", function () { if (q.value) group = null; apply(); });
  $("showall").addEventListener("click", function () { group = null; q.value = ""; apply(); q.focus(); });
  function open() {
    var m = /^#(tic-\d+)$/.exec(location.hash), o = m && $(m[1]); if (!o) return;
    if (o.hidden) { group = o.dataset.group; q.value = ""; apply(); }
    o.open = true; o.scrollIntoView({ block: "start", behavior: calm ? "auto" : "smooth" }); o.querySelector("summary").focus({ preventScroll: true });
  }
  addEventListener("hashchange", open);
  document.addEventListener("click", function (ev) { var a = ev.target.closest('a[href^="#tic-"]'); if (a && a.getAttribute("href") === location.hash) { ev.preventDefault(); open(); } });
  group = "candidate"; apply(); open();

  /* ---- blind-test chart tooltips ---- */
  var chart = $("chart"), ct = $("ctip");
  function ctip(ev) {
    var a = ev.target.closest && ev.target.closest("a[data-tip]"); if (!a) { ct.hidden = true; return; }
    var b = a.getBoundingClientRect(), c = chart.getBoundingClientRect();
    showTip(ct, chart, b.left - c.left + b.width / 2, b.top - c.top, a.dataset.tip.split("|"));
  }
  chart.addEventListener("pointerover", ctip); chart.addEventListener("focusin", ctip);
  chart.addEventListener("pointerleave", function () { ct.hidden = true; }); chart.addEventListener("focusout", function () { ct.hidden = true; });
  addEventListener("keydown", function (ev) { if (ev.key === "Escape") { tip.hidden = ct.hidden = true; } });
})();
