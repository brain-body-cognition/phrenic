/* Lab drawing: stacked sensor strips, flow-volume and chest-abdomen loops, breath statistics. */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme, PL = root.PhrenicPlot, S = root.BreathSim;
  var MUTED = T.muted, LINE = T.line, GRID = T.grid, SANS = T.sans, TRUE_LINE = "#a3adb9";

  // Each recording, with the semantic tone of its trace.
  var STRIPS = {
    volume: {name: "Lung volume", unit: "L above rest", tone: "air"},
    flow: { name: "Airflow", unit: "L/s", tone: "air" },
    pressure: { name: "Nasal pressure", unit: "a.u.", tone: "air" },
    therm: { name: "Nasal thermistor", unit: "a.u.", tone: "air" },
    bands: { name: "Dual RIP bands", unit: "L; chest solid, abdomen dashed", tone: "belt" },
    bandsum: { name: "Sum of both bands", unit: "L", tone: "belt" },
    belt: { name: "AC scanner belt", unit: "a.u.", tone: "belt" },
    ecg: { name: "Chest ECG", unit: "mV", tone: "heart" },
    ppg: { name: "Finger pulse (PPG)", unit: "a.u.", tone: "heart" },
    bp: { name: "Arterial BP", unit: "mmHg", tone: "heart" },
    spo2: { name: "Pulse oximetry", unit: "%", tone: "co2" },
    capno: { name: "CO\u2082 capnogram", unit: "mmHg", tone: "co2" },
    imped: { name: "Thoracic impedance", unit: "\u03a9", tone: "belt" },
    effort: { name: "Phrenic muscle effort", unit: "P_mus, cmH\u2082O", tone: "drive" },
    megAp: { name: "MEG head position", unit: "front\u2013back, mm", tone: null },
    megPitch: { name: "MEG head pitch", unit: "degrees", tone: null },
    mri: { name: "MRI B0 shift", unit: "mm; sub-TR line, volume-TR dots", tone: "air" },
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
    if (k === "volume") out.main.push({ t: T_, y: V, color: c });
    else if (k === "flow") out.main.push({ t: T_, y: sim.flow, color: c });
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
    } else if (k === "bp") {
      out.main.push({ t: T_, y: sim.bp, color: c, width: 1.25 });
      if (sim.bpMap) out.main.push({ t: T_, y: sim.bpMap, color: T.ink, dash: [4, 3], width: 1.0, alpha: 0.65 });
      out.overlay.push(o(T_, inner(V, sim.bp, 0.12), 0.45));
    } else if (k === "spo2") {
      out.main.push({ t: T_, y: sim.spo2, color: c, width: 1.5 });
      if (sim.spo2True) out.main.push({ t: T_, y: sim.spo2True, color: c, dash: [3, 3], width: 1.0, alpha: 0.55 });
      out.overlay.push(o(T_, inner(V, sim.spo2, 0.12), 0.4));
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
    (sim.co2Windows || []).forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: T.rgba(T.co2[0], 0.13), label: "Inhaled CO₂", color: T.co2[0] }); });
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
      var ciBand = (o.ciBands && root.PhrenicCI) ? root.PhrenicCI.predictiveBand(k, sim, ser.main) : null;
      if (ciBand) list = list.concat([{ t: ciBand.t, y: ciBand.lo90 }, { t: ciBand.t, y: ciBand.hi90 }]);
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
      if (ciBand && root.PhrenicCI) root.PhrenicCI.drawRibbon(ctx, ciBand, colour(k), X, Y);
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
    var narrow = fv && fv.parentElement && fv.parentElement.clientWidth <= 360;
    PL.loop(fv, { height: narrow ? 196 : undefined, segments: loopSegments(sim, summary, sim.volume, sim.flow, T.air[0]), xLabel: "Volume above rest (L)",
      yLabel: "Flow (L/s), breathing in up", xFromZero: true, steady: store ? [store, "fv"] : null });
    PL.loop(km, { height: narrow ? 196 : undefined, segments: loopSegments(sim, summary, sim.ab, sim.rc, T.belt[0]), xLabel: "Abdomen band (L)",
      yLabel: "Chest band (L)", steady: store ? [store, "km"] : null });
  }


  // ------------------------------------------------------------------
  // Breath statistics along the Respome / Breathalyse axes, from ordinary (non-sigh) breaths.
  // rows: [{ lo, hi, sigh, vt, tptef, vee, phase, pmus }] with sample indices into sim.
  // ------------------------------------------------------------------
  function med(a) { a = a.filter(isFinite).sort(function (x, y) { return x - y; }); var n = a.length; return n ? (n % 2 ? a[(n - 1) / 2] : 0.5 * (a[n / 2 - 1] + a[n / 2])) : NaN; }
  function mean(a) { a = a.filter(isFinite); return a.length ? a.reduce(function (s, v) { return s + v; }, 0) / a.length : NaN; }
  function cv(a) {
    a = a.filter(isFinite);
    if (a.length < 3) return NaN;
    var m = mean(a), ss = 0;
    a.forEach(function (v) { ss += (v - m) * (v - m); });
    return 100 * Math.sqrt(ss / (a.length - 1)) / m;
  }
  // Lag-1 autocorrelation of a breath-by-breath series.
  function ar1(a) {
    a = a.filter(isFinite);
    if (a.length < 6) return NaN;
    var m = mean(a), num = 0, den = 0;
    for (var i = 0; i < a.length; i++) { den += (a[i] - m) * (a[i] - m); if (i) num += (a[i] - m) * (a[i - 1] - m); }
    return den > 0 ? num / den : NaN;
  }
  function slopeFit(y, i0, i1, fs) {
    var n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (var i = i0; i <= i1; i++) { var x = (i - i0) / fs; n++; sx += x; sy += y[i]; sxx += x * x; sxy += x * y[i]; }
    return n > 2 ? (n * sxy - sx * sy) / (n * sxx - sx * sx) : NaN;
  }
  // R peaks: local maxima above 55% of the largest beat, at least 0.3 s apart.
  function rPeaks(ecg, t) {
    var out = [], mx = 0, i;
    if (!ecg || !t || ecg.length < 3) return out;
    for (i = 0; i < ecg.length; i++) if (ecg[i] > mx) mx = ecg[i];
    var thr = 0.55 * mx, last = -Infinity;
    for (i = 1; i < ecg.length - 1; i++) {
      if (ecg[i] < thr || ecg[i] < ecg[i - 1] || ecg[i] < ecg[i + 1]) continue;
      if (t[i] - last < 0.3) { if (out.length && ecg[i] > ecg[out[out.length - 1]]) { out[out.length - 1] = i; last = t[i]; } continue; }
      out.push(i); last = t[i];
    }
    return out.map(function (k) { return t[k]; });
  }

  function breathStats(sim, rows) {
    var fs = sim.fs, n = sim.n, flow = sim.flow, pmus = sim.pmus, capno = sim.capno, time = sim.time;
    var d = Math.max(0, Math.round((sim.params.capno_delay_s || 0) * fs));
    var B = rows.filter(function (r) { return !r.sigh && r.lo >= 0 && r.hi < n && r.hi - r.lo > fs; }).slice(-16);
    var per = B.map(function (r) {
      var k, pk = r.lo, pv = -Infinity;
      for (k = r.lo; k <= r.hi; k++) if (flow[k] > pv) { pv = flow[k]; pk = k; }
      var ie = r.hi;
      for (k = pk; k <= r.hi; k++) if (flow[k] <= 0) { ie = k; break; }
      var ev = Infinity, ek = ie;
      for (k = ie; k <= r.hi; k++) if (flow[k] < ev) { ev = flow[k]; ek = k; }
      var qpeak = -ev, thr = Math.max(0.02, 0.08 * qpeak), pause = 0;
      for (k = r.hi; k > ek && Math.abs(flow[k]) < thr; k--) pause++;
      var sum = 0, m = 0;
      for (k = ie; k <= r.hi - pause; k++) { sum += -flow[k]; m++; }
      var et = NaN, slope = NaN, te = r.hi - ie;
      if (capno && r.hi + d < n && te > 0.6 * fs) {
        et = -Infinity;
        for (k = ie + d; k <= r.hi + d; k++) if (capno[k] > et) et = capno[k];
        slope = slopeFit(capno, ie + d + Math.round(0.35 * te), r.hi + d - Math.round(0.1 * te), fs);
      }
      var pm = r.pmus;
      if (pmus) { pm = -Infinity; for (k = r.lo; k <= r.hi; k++) if (pmus[k] > pm) pm = pmus[k]; }
      var tt = (r.hi - r.lo) / fs;
      return {
        tt: tt, duty: (ie - r.lo) / fs / tt, pause: pause / fs, tpif: (pk - r.lo) / Math.max(1, ie - r.lo), tptef: r.tptef,
        flat: qpeak > 1e-6 && m ? sum / m / qpeak : NaN, vt: r.vt, vee: r.vee, phase: r.phase, pmus: pm, etco2: et, slope: slope,
        t0: time[r.lo], t1: time[r.hi]
      };
    });
    function col(k) { return per.map(function (p) { return p[k]; }); }
    var rate = 60 / med(col("tt")), vt = med(col("vt"));
    // Heart rate from R-R intervals; RSA as the median within-breath swing in instantaneous rate.
    var beats = rPeaks(sim.ecg, sim.ecgTime), hrT = [], hr = [], i;
    for (i = 1; i < beats.length; i++) { hrT.push(0.5 * (beats[i] + beats[i - 1])); hr.push(60 / (beats[i] - beats[i - 1])); }
    var rsa = per.map(function (p) {
      var lo = Infinity, hi = -Infinity, c = 0;
      for (var j = 0; j < hr.length; j++) if (hrT[j] >= p.t0 && hrT[j] <= p.t1) { lo = Math.min(lo, hr[j]); hi = Math.max(hi, hr[j]); c++; }
      return c >= 2 ? hi - lo : NaN;
    });
    return {
      n: per.length,
      rate: rate, cycleCv: cv(col("tt")), ar1: ar1(col("tt")), duty: med(col("duty")), pause: med(col("pause")),
      vt: vt, ve: vt * rate, vee: med(col("vee")), vtCv: cv(col("vt")),
      tpif: med(col("tpif")), tptef: med(col("tptef")), flat: med(col("flat")), pmus: med(col("pmus")), phase: med(col("phase")),
      etco2: med(col("etco2")), slope: med(col("slope")), hr: hr.length ? 60 / med(beats.slice(1).map(function (b, j) { return b - beats[j]; })) : NaN, rsa: med(rsa)
    };
  }

  function drawStats(el, s) {
    function v(x, dd) { return isFinite(x) ? Number(x).toFixed(dd).replace("-", "\u2212") : "\u2013"; }
    var groups = [
      ["Timing & variability", "drive", [
        ["Breathing rate", v(s.rate, 1), "/min"], ["Cycle duration CV", v(s.cycleCv, 1), "%"], ["Timing persistence", v(s.ar1, 2), "AR(1) \u03c6"],
        ["Duty cycle", v(s.duty, 2), "Ti/Ttot"], ["End-expiratory pause", v(s.pause, 2), "s"]]],
      ["Volume & ventilation", "air", [
        ["Tidal volume", v(s.vt, 2), "L"], ["Minute ventilation", v(s.ve, 1), "L/min"], ["Air trapping", v(s.vee, 2), "L, Vee"], ["Depth variability", v(s.vtCv, 1), "% Vt CV"]]],
      ["Airway shape & mechanics", "belt", [
        ["Inspiratory peak timing", v(s.tpif, 2), "tPTIF/Ti"], ["Expiratory peak timing", v(s.tptef, 2), "tPTEF/Te"],
        ["Expiratory flatness", v(s.flat, 2), "Qmean/Qpeak"], ["Peak phrenic effort", v(s.pmus, 1), "cmH\u2082O"], ["Chest\u2013abdomen phase", v(s.phase, 0), "\u00b0"]]],
      ["Gas & cardiorespiratory", "heart", [
        ["End-tidal CO\u2082", v(s.etco2, 1), "mmHg"], ["Phase III slope", v(s.slope, 1), "mmHg/s"], ["Heart rate", v(s.hr, 1), "bpm"], ["RSA modulation", v(s.rsa, 1), "bpm"]]]
    ];
    if (!el.children.length) {
      var tips = {
        "Breathing rate": "rate", "Cycle duration CV": "cycleCv", "Timing persistence": "ar1",
        "Duty cycle": "duty", "End-expiratory pause": "pause", "Tidal volume": "vt",
        "Minute ventilation": "ve", "Air trapping": "vee", "Depth variability": "vtCv",
        "Inspiratory peak timing": "tptif", "Expiratory peak timing": "tptef", "Expiratory flatness": "flat",
        "Peak phrenic effort": "pmus", "Chest–abdomen phase": "phase", "End-tidal CO₂": "etco2",
        "Phase III slope": "slope", "Heart rate": "hr", "RSA modulation": "rsa"
      };
      el.innerHTML = groups.map(function (g) {
        return '<section class="stat-group tone-' + g[1] + '"><h4>' + g[0] + '</h4><dl>' + g[2].map(function (r) {
          return '<dt>' + r[0] + (tips[r[0]] ? ' <span data-info="' + tips[r[0]] + '"></span>' : '') + '</dt><dd><b></b><small>' + r[2] + '</small></dd>';
        }).join("") + '</dl></section>';
      }).join("");
      root.Phrenic.info.enhance(el);
    }
    groups.forEach(function(g,i){ el.children[i].querySelectorAll("dd b").forEach(function(b,j){b.textContent=g[2][j][1];}); });

  }


  root.PhrenicLabPlots = { STRIPS: STRIPS, colour: colour, stripSeries: stripSeries, eventSpans: eventSpans, drawStrips: drawStrips, drawLoops: drawLoops, breathStats: breathStats, drawStats: drawStats };
})(window);
