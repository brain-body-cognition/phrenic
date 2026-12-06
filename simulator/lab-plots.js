/* Lab drawing: stacked sensor strips, flow-volume and chest-abdomen loops, breath statistics. */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme, PL = root.PhrenicPlot, S = root.BreathSim;
  var MUTED = T.muted, LINE = T.line, GRID = T.grid, SANS = T.sans, TRUE_LINE = "#a3adb9";

  // Each recording, with the semantic tone of its trace.
  var STRIPS = {
    flow: { name: "Airflow", unit: "L/s", tone: "air" },
    pressure: { name: "Nasal pressure", unit: "a.u.", tone: "air" },
    therm: { name: "Nasal thermistor", unit: "a.u.", tone: "air" },
    bands: { name: "Dual RIP bands", unit: "L; chest solid, abdomen dashed", tone: "belt" },
    bandsum: { name: "Sum of both bands", unit: "L", tone: "belt" },
    belt: { name: "AC scanner belt", unit: "a.u.", tone: "belt" },
    ecg: { name: "Chest ECG", unit: "mV", tone: "heart" },
    ppg: { name: "Finger pulse (PPG)", unit: "a.u.", tone: "heart" },
    capno: { name: "CO\u2082 capnogram", unit: "mmHg", tone: "co2" },
    imped: { name: "Thoracic impedance", unit: "\u03a9", tone: "belt" },
    effort: { name: "Phrenic muscle effort", unit: "P_mus, cmH\u2082O", tone: "drive" },
    megAp: { name: "MEG head position", unit: "front\u2013back, mm", tone: null },
    megPitch: { name: "MEG head pitch", unit: "degrees", tone: null },
    mri: { name: "MRI head shift", unit: "mm; line within volumes, dots per volume", tone: null },
    bold: { name: "BOLD CO\u2082 wave", unit: "%, once per volume", tone: "co2" }
  };
  function colour(k) { return T.on(STRIPS[k].tone); }

  function span(a) { var lo = Infinity, hi = -Infinity; for (var i = 0; i < a.length; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; } if (!isFinite(lo)) return [-1, 1]; return hi - lo < 1e-9 ? [lo - 0.5, hi + 0.5] : [lo, hi]; }
  function rescale(a, lo, hi) {
    var r = span(a), out = new Float64Array(a.length), k = (hi - lo) / (r[1] - r[0]);
    for (var i = 0; i < a.length; i++) out[i] = lo + (a[i] - r[0]) * k;
    return out;
  }

  // Main and "true signal" series for one strip.
  function stripSeries(k, sim) {
    var T_ = sim.time, V = sim.volume, c = colour(k), out = { main: [], overlay: [] }, i;
    function o(t, y, alpha) { return { t: t, y: y, color: TRUE_LINE, alpha: alpha || 0.75, width: 1.1 }; }
    function inner(ref, y, pad) { var r = span(y); return rescale(ref, r[0] + pad * (r[1] - r[0]), r[1] - pad * (r[1] - r[0])); }
    if (k === "flow") out.main.push({ t: T_, y: sim.flow, color: c });
    else if (k === "pressure") {
      var r = span(sim.pressure), half = Math.max(Math.abs(r[1] - 0.1), Math.abs(r[0] - 0.1)), fr = span(sim.flow);
      var kf = half / Math.max(Math.abs(fr[0]), Math.abs(fr[1]), 1e-9), lin = new Float64Array(sim.n);
      for (i = 0; i < sim.n; i++) lin[i] = 0.1 + sim.flow[i] * kf;
      out.main.push({ t: T_, y: sim.pressure, color: c });
      out.overlay.push(o(T_, lin));
    } else if (k === "bands") {
      var rcf = sim.params.rc_fraction, tr = new Float64Array(sim.n), ta = new Float64Array(sim.n);
      for (i = 0; i < sim.n; i++) { tr[i] = rcf * V[i]; ta[i] = (1 - rcf) * V[i]; }
      out.main.push({ t: T_, y: sim.rc, color: c }, { t: T_, y: sim.ab, color: c, dash: [5, 3] });
      out.overlay.push(o(T_, tr), o(T_, ta));
    } else if (k === "bandsum") {
      var sum = new Float64Array(sim.n);
      for (i = 0; i < sim.n; i++) sum[i] = sim.rc[i] + sim.ab[i];
      out.main.push({ t: T_, y: sum, color: c });
      out.overlay.push(o(T_, V));
    } else if (k === "belt") {
      var off = S.median(sim.belt) - S.median(sim.beltSource), src = new Float64Array(sim.n);
      for (i = 0; i < sim.n; i++) src[i] = sim.beltSource[i] + off;
      out.main.push({ t: T_, y: sim.belt, color: c });
      out.overlay.push(o(T_, src));
      out.rangeWithOverlay = true;
      if (sim.rail !== null) out.rail = sim.rail;
    } else if (k === "ecg") {
      out.main.push({ t: sim.ecgTime, y: sim.ecg, color: c, width: 1.1 });
      out.overlay.push(o(T_, inner(V, sim.ecg, 0.15), 0.5));
    } else if (k === "ppg") {
      out.main.push({ t: T_, y: sim.ppg, color: c });
      out.overlay.push(o(T_, inner(V, sim.ppg, 0.15), 0.5));
    } else if (k === "capno" || k === "imped" || k === "megAp" || k === "megPitch") {
      out.main.push({ t: T_, y: sim[k], color: c });
      out.overlay.push(o(T_, inner(k === "imped" ? sim.rc : V, sim[k], 0.1), 0.5));
    } else if (k === "therm") {
      out.main.push({ t: T_, y: sim.therm, color: c });
      out.overlay.push(o(T_, sim.flow));
      out.rangeWithOverlay = true;
    } else if (k === "bold") {
      out.main.push({ t: sim.mriVolTime, y: sim.bold, color: c }, { t: sim.mriVolTime, y: sim.bold, color: c, dots: true });
    } else if (k === "effort") out.main.push({ t: T_, y: sim.pmus, color: c });
    else if (k === "mri") {
      out.main.push({ t: sim.mriSubTime, y: sim.mriSub, color: c });
      out.main.push({ t: sim.mriVolTime, y: sim.mriVol, color: c, dash: [4, 3], width: 1.2 }, { t: sim.mriVolTime, y: sim.mriVol, color: c, dots: true });
      out.overlay.push(o(T_, sim.pe));
      out.rangeWithOverlay = true;
    }
    return out;
  }

  // Shaded event windows; artefacts (clipping, loose strap) in terracotta.
  function eventSpans(sim, beltShown) {
    var spans = [], ev = "rgba(11,30,51,0.06)", alt = T.alt[0];
    sim.sighWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: ev, label: "Sigh", color: MUTED }); });
    sim.holdWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(11,30,51,0.08)", label: "Breath hold", color: MUTED }); });
    (sim.obstructiveWindows || []).forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(11,30,51,0.10)", label: "Obstructive apnoea", color: T.ink }); });
    sim.swallowWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: ev, label: "Swallow", color: MUTED }); });
    if (beltShown) {
      sim.looseWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: T.rgba(alt, 0.12), label: "Loose strap", color: alt }); });
      var start = -1, labelled = false;
      for (var i = 0; i <= sim.n; i++) {
        var c = i < sim.n && sim.clipped[i];
        if (c && start < 0) start = i;
        if (!c && start >= 0) {
          spans.push({ a: start / sim.fs, b: i / sim.fs, fill: T.rgba(alt, 0.16), label: labelled ? null : "Rail clipped", color: alt });
          labelled = true; start = -1;
        }
      }
    }
    return spans;
  }

  function wrapText(ctx, text, x, y, maxW, lh, maxY) {
    var words = text.split(" "), line = "", lines = 0;
    function put(s) { if (maxY === undefined || y + lines * lh <= maxY) ctx.fillText(s, x, y + lines * lh); lines++; }
    words.forEach(function (w) {
      var test = line ? line + " " + w : w;
      if (ctx.measureText(test).width > maxW && line) { put(line); line = w; } else line = test;
    });
    if (line) put(line);
    return lines;
  }

  // Stacked strips on one time axis. o: { keys, overlay, steady(k, r), highlight: { key: true } }.
  function drawStrips(cv, sim, t0, spanS, o) {
    var W = cv.parentElement.clientWidth, narrow = W < 640, keys = o.keys;
    var total = narrow ? 460 : 600, h = keys.length ? PL.clamp(total / keys.length, 62, 220) : 0;
    var top = 22, axisH = 30, H = keys.length ? top + h * keys.length + axisH : 60, ctx = PL.setup(cv, W, H);
    if (!keys.length) { ctx.fillStyle = MUTED; ctx.font = "14px " + SANS; ctx.fillText("No recordings selected.", 0, 30); return null; }
    var nameW = narrow ? 84 : 124, x0 = nameW + 40, x1 = W - 6, plotH = h * keys.length, off = sim.labelOffset || 0, s;
    function X(t) { return x0 + (t - t0) / spanS * (x1 - x0); }
    var geom = { x0: x0, x1: x1, t0: t0, span: spanS, top: top, bottom: top + plotH, rowH: h, keys: keys };

    keys.forEach(function (k, idx) {
      if (!o.highlight[k]) return;
      var c = colour(k);
      ctx.fillStyle = T.rgba(c, 0.06); ctx.fillRect(0, top + idx * h, x1, h);
      ctx.fillStyle = c; ctx.fillRect(0, top + idx * h + 4, 3, h - 8);
    });
    var spans = eventSpans(sim, keys.indexOf("belt") >= 0), lastRight = -Infinity;
    ctx.save();
    ctx.beginPath(); ctx.rect(x0, 0, x1 - x0, H); ctx.clip();
    spans.forEach(function (sp) { ctx.fillStyle = sp.fill; ctx.fillRect(X(sp.a), top, Math.max(1.5, X(sp.b) - X(sp.a)), plotH); });
    ctx.font = "12px " + SANS;
    spans.slice().sort(function (p, q) { return p.a - q.a; }).forEach(function (sp) {
      if (!sp.label || X(sp.b) < x0 || X(sp.a) > x1) return;
      var cx = X((Math.max(sp.a, t0) + Math.min(sp.b, t0 + spanS)) / 2), w = ctx.measureText(sp.label).width, left = PL.clamp(cx - w / 2, x0, x1 - w);
      if (left < lastRight + 8) return;
      ctx.fillStyle = sp.color; ctx.fillText(sp.label, left, 14);
      lastRight = left + w;
    });
    ctx.restore();

    var step = PL.timeStep(spanS), minor = step >= 5 ? 1 : step / 2, a0 = off + t0;
    for (s = Math.ceil(a0 / minor - 1e-9) * minor; s <= a0 + spanS + 1e-9; s += minor) {
      var major = Math.abs(s / step - Math.round(s / step)) < 1e-6, gx = Math.round(X(s - off)) + 0.5;
      ctx.strokeStyle = major ? LINE : GRID; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(gx, top); ctx.lineTo(gx, top + plotH); ctx.stroke();
    }
    ctx.fillStyle = MUTED; ctx.font = "12px " + SANS; ctx.textAlign = "center";
    for (s = Math.ceil(a0 / step - 1e-9) * step; s <= a0 + spanS + 1e-9; s += step) {
      var lx = X(s - off);
      if (lx > x0 + 6 && lx < x1 - 6) ctx.fillText(String(+s.toFixed(3)), lx, top + plotH + 16);
    }
    ctx.fillText("Time (s)", (x0 + x1) / 2, Math.min(H - 2, top + plotH + 29));
    ctx.textAlign = "left";

    keys.forEach(function (k, idx) {
      var yTop = top + idx * h, yBot = yTop + h, ser = stripSeries(k, sim), list = ser.main.slice();
      ctx.strokeStyle = LINE; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(0, Math.round(yBot) + 0.5); ctx.lineTo(x1, Math.round(yBot) + 0.5); ctx.stroke();
      if (ser.rangeWithOverlay && o.overlay) list = list.concat(ser.overlay);
      var r = PL.rangeVis(list, t0, t0 + spanS);
      if (o.steady) r = o.steady(k, r);
      var pad = (r[1] - r[0]) * 0.08, lo = r[0] - pad, hi = r[1] + pad;
      function Y(v) { return yBot - 6 - (v - lo) / (hi - lo) * (h - 12); }
      var ticks = PL.niceTicks(r[0], r[1], PL.clamp(Math.floor(h / 28), 2, 5)), tstep = ticks.length > 1 ? ticks[1] - ticks[0] : 1;
      ctx.font = "11px " + SANS; ctx.textAlign = "right";
      ticks.forEach(function (v) {
        var ty = Math.round(Y(v)) + 0.5;
        if (ty < yTop + 6 || ty > yBot - 3) return;
        ctx.strokeStyle = GRID; ctx.beginPath(); ctx.moveTo(x0, ty); ctx.lineTo(x1, ty); ctx.stroke();
        ctx.strokeStyle = MUTED; ctx.beginPath(); ctx.moveTo(x0 - 4, ty); ctx.lineTo(x0, ty); ctx.stroke();
        ctx.fillStyle = MUTED; ctx.fillText(PL.tickText(v, tstep), x0 - 6, ty + 4);
      });
      ctx.textAlign = "left";
      ctx.strokeStyle = LINE; ctx.beginPath(); ctx.moveTo(x0 + 0.5, yTop + 4); ctx.lineTo(x0 + 0.5, yBot - 2); ctx.stroke();
      ctx.save();
      ctx.beginPath(); ctx.rect(x0, yTop, x1 - x0, h); ctx.clip();
      if (o.overlay) ser.overlay.forEach(function (ov) { PL.drawSeries(ctx, ov, X, Y); });
      if (ser.rail !== undefined) {
        ctx.strokeStyle = T.alt[0]; ctx.setLineDash([5, 4]); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(x0, Y(ser.rail)); ctx.lineTo(x1, Y(ser.rail)); ctx.stroke(); ctx.setLineDash([]);
      }
      ser.main.forEach(function (m) { PL.drawSeries(ctx, m, X, Y); });
      ctx.restore();
      var nx = 12;
      ctx.fillStyle = colour(k); ctx.fillRect(0, yTop + 9, 8, 8);
      ctx.fillStyle = T.ink; ctx.font = (o.highlight[k] ? "600 " : "500 ") + "13px " + SANS;
      var used = wrapText(ctx, STRIPS[k].name, nx, yTop + 17, nameW - nx - 4, 16, yBot - 4);
      ctx.fillStyle = MUTED; ctx.font = "11px " + SANS;
      var unitY = yTop + 17 + used * 16;
      if (unitY <= yBot - 6) wrapText(ctx, STRIPS[k].unit, nx, unitY, nameW - nx - 4, 13.5, yBot - 4);
    });
    return geom;
  }

  // Breath segments for the loops: older breaths faint, the newest bold, the breath in progress with a dot.
  function loopSegments(sim, summary, xs, ys, color) {
    var segs = summary.breaths.map(function (rw) { return { lo: Math.round(rw.start * sim.fs), hi: Math.min(sim.n - 1, Math.round(rw.end * sim.fs)), sigh: rw.sigh }; });
    if (summary.current && summary.current[1] > summary.current[0]) segs.push({ lo: summary.current[0], hi: summary.current[1], current: true });
    var hasCurrent = segs.some(function (sg) { return sg.current; }), lastNormal = -1;
    if (!hasCurrent) segs.forEach(function (sg, i) { if (!sg.sigh) lastNormal = i; });
    return segs.map(function (sg, i) {
      var bold = sg.current || i === lastNormal;
      return { xs: xs, ys: ys, lo: sg.lo, hi: sg.hi, color: color, alpha: bold ? 1 : sg.sigh ? 0.6 : 0.25, width: bold ? 1.9 : 1.1, dash: sg.sigh ? [4, 3] : null, dot: sg.current };
    });
  }
  function drawLoops(fv, km, sim, summary, store) {
    PL.loop(fv, { segments: loopSegments(sim, summary, sim.volume, sim.flow, T.air[0]), xLabel: "Volume above resting level (L)",
      yLabel: "Flow (L/s), breathing in up", xFromZero: true, steady: store ? [store, "fv"] : null });
    PL.loop(km, { segments: loopSegments(sim, summary, sim.ab, sim.rc, T.belt[0]), xLabel: "Abdomen band (L)",
      yLabel: "Chest band (L)", steady: store ? [store, "km"] : null });
  }

  function drawNumbers(el, summary, lungModel) {
    function v(x, d) { return isFinite(x) ? Number(x).toFixed(d) : "\u2013"; }
    var rows = [
      [v(summary.rate, 1), "breaths per minute"],
      [v(summary.vt, 2), "litres per breath (tidal volume)"],
      [v(summary.tptef, 2), "tPTEF/Te: when expiratory flow peaks, as a share of breathing out"],
      [v(summary.vee, 2), "litres left in the lungs at the end of breathing out"],
      [isFinite(summary.phase) ? Number(summary.phase).toFixed(0) + "\u00b0" : "\u2013", "chest\u2013abdomen phase (negative: abdomen first)"]
    ];
    if (lungModel && isFinite(summary.pmus)) rows.push([v(summary.pmus, 1), "cmH\u2082O peak breathing muscle effort"]);
    el.innerHTML = rows.map(function (r) { return "<dt>" + r[0] + "</dt><dd>" + r[1] + "</dd>"; }).join("");
  }

  root.PhrenicLabPlots = { STRIPS: STRIPS, colour: colour, drawStrips: drawStrips, drawLoops: drawLoops, drawNumbers: drawNumbers };
})(window);
