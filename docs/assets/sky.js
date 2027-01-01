/* Draws catalogue rows on two polar star charts (Lambert equal-area), seen from Earth.
   Data: assets/sky.json, built from results/eumemic_gaia_dr4_readiness.csv. */
(function () {
  "use strict";
  var RAD = Math.PI / 180;
  // unit-disc position for a hemisphere; 0h at the bottom, equator at the rim
  function project(ra, dec, south) {
    var d = south ? -dec : dec;
    if (d < 0) return null;
    var r = Math.SQRT2 * Math.sin((90 - d) * RAD / 2), a = ra * RAD * (south ? -1 : 1);
    return [r * Math.sin(a), r * Math.cos(a)];
  }
  function token(el, name) { return getComputedStyle(el).getPropertyValue(name).trim(); }
  var LAYER = {
    all: function () { return 1; },
    fp: function (f) { return f & 1; },
    queue: function (f) { return f & 2; },
    blind: function (f) { return f & 4; }
  };
  function draw(cv, data, o) {
    var size = cv.clientWidth, dpr = o.dpr || Math.min(window.devicePixelRatio || 1, 3);
    if (!size) return [];
    if (cv.width !== Math.round(size * dpr)) { cv.width = cv.height = Math.round(size * dpr); }
    var c = cv.getContext("2d"), m = size / 2, R = m - Math.max(23, size * 0.045), k = Math.max(0.72, size / 480);
    var ink = token(cv, "--ink"), faint = token(cv, "--grid"), mute = token(cv, "--mute"),
      cand = token(cv, "--cand"), fpc = token(cv, "--disp"), plate = token(cv, "--plate");
    c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, size, size);
    c.fillStyle = plate; c.beginPath(); c.arc(m, m, R, 0, 7); c.fill();
    c.strokeStyle = faint; c.lineWidth = 1;
    [30, 60].forEach(function (d) { c.beginPath(); c.arc(m, m, R * Math.SQRT2 * Math.sin((90 - d) * RAD / 2), 0, 7); c.stroke(); });
    for (var h = 0; h < 24; h += 3) {
      var e = project(h * 15, 0, o.south), b = project(h * 15, 80, o.south);
      b = o.south ? project(h * 15, -80, true) : b;
      c.beginPath(); c.moveTo(m + b[0] * R, m + b[1] * R); c.lineTo(m + e[0] * R, m + e[1] * R); c.stroke();
    }
    c.strokeStyle = ink; c.lineWidth = 1.5; c.beginPath(); c.arc(m, m, R, 0, 7); c.stroke();
    // ecliptic
    c.save(); c.setLineDash([5, 5]); c.strokeStyle = mute; c.lineWidth = 1.2; c.beginPath();
    var on = false;
    for (var l = (o.south ? 180 : 0); l <= (o.south ? 360 : 180); l += 2) {
      var dec = Math.asin(Math.sin(23.44 * RAD) * Math.sin(l * RAD)) / RAD;
      var ra = Math.atan2(Math.cos(23.44 * RAD) * Math.sin(l * RAD), Math.cos(l * RAD)) / RAD;
      var q = project(ra, o.south ? Math.min(dec, 0) : Math.max(dec, 0), o.south);
      if (on) c.lineTo(m + q[0] * R, m + q[1] * R); else { c.moveTo(m + q[0] * R, m + q[1] * R); on = true; }
    }
    c.stroke(); c.restore();
    // rim labels
    c.fillStyle = mute; c.font = "500 " + Math.max(11, 12 * Math.min(k, 1.3)) + "px Archivo, sans-serif"; c.textAlign = "center"; c.textBaseline = "middle";
    if (o.labels !== false) [0, 6, 12, 18].forEach(function (h) { var p = project(h * 15, 0, o.south), f = (m + R) / 2 / R * 1.004; c.fillText(h + "h", m + p[0] * R * f, m + p[1] * R * f); });

    var sel = LAYER[o.layer || "all"], pts = [], hi = [], t = o.exposure == null ? 1 : o.exposure;
    data.rows.forEach(function (r, i) {
      var p = project(r[1], r[2], o.south);
      if (!p || (r[2] === 0 && o.south)) return;
      var x = m + p[0] * R, y = m + p[1] * R, s = (0.75 + Math.pow(Math.max(0, 13.5 - r[3]), 0.9) * 0.62) * k;
      var q = { i: i, x: x, y: y, s: s, r: r }; pts.push(q);
      if (o.layer && o.layer !== "all" && sel(r[8])) { hi.push(q); return; }
      // a long exposure shows bright stars first
      var a = Math.min(1, Math.max(0, (t * 1.35 - (r[3] - 7) / 6.5) * 4));
      if (!a) return;
      c.globalAlpha = a * (o.layer === "all" || !o.layer ? 0.9 : 0.2);
      c.fillStyle = ink; c.beginPath(); c.arc(x, y, s, 0, 7); c.fill();
    });
    c.globalAlpha = 1;
    hi.forEach(function (q) {
      var col = q.r[8] & 1 ? fpc : cand;
      if (o.layer === "blind") {
        c.fillStyle = ink; c.beginPath(); c.arc(q.x, q.y, q.s, 0, 7); c.fill();
        c.strokeStyle = col; c.lineWidth = 2.2; c.beginPath(); c.arc(q.x, q.y, 7.5 * Math.min(k, 1.2), 0, 7); c.stroke();
      } else { c.globalAlpha = 0.92; c.fillStyle = col; c.beginPath(); c.arc(q.x, q.y, q.s + 0.45, 0, 7); c.fill(); c.globalAlpha = 1; }
    });
    pts.forEach(function (q) {
      if (q.i !== o.picked) return;
      c.strokeStyle = plate; c.lineWidth = 6; c.beginPath(); c.arc(q.x, q.y, 11, 0, 7); c.stroke();
      c.strokeStyle = cand; c.lineWidth = 2.6; c.beginPath(); c.arc(q.x, q.y, 11, 0, 7); c.stroke();
    });
    return pts;
  }
  window.Sky = { draw: draw, project: project };
})();
