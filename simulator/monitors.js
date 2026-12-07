/*
 * Real-world hardware monitor renderers for Phrenic:
 *  - drawLabBench(): Design B time-aligned multi-instrument bench (any sensor subset/order)
 *  - drawExploreMonitor(): five authentic physical hardware enclosures for Explore settings
 */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme, PL = root.PhrenicPlot, LP = root.PhrenicLabPlots, S = root.BreathSim;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }
  function spanOf(a) {
    var lo = Infinity, hi = -Infinity;
    for (var i = 0; i < a.length; i++) { var v = a[i]; if (isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; } }
    return !isFinite(lo) ? [-1, 1] : (hi - lo < 1e-6 ? [lo - 0.5, hi + 0.5] : [lo, hi]);
  }

  // Compact telemetry summary computed directly from the live or snapshot window.
  function liveMetrics(sim) {
    var p = sim.params || {}, breaths = sim.breaths || [];
    var normal = breaths.filter(function (b) { return !b.sigh; }).slice(-5);
    function medB(k) { return S.median(normal.map(function (b) { return b[k]; }).filter(isFinite)); }
    var dur = medB("duration");
    var rr = isFinite(dur) && dur > 0 ? 60 / dur : (p.rate_bpm || 14);
    var vt = isFinite(medB("vt")) ? medB("vt") : (p.vt_l || 0.5);
    var ve = vt * rr, tptef = medB("tptef"), vee = Math.max(0, medB("vee") || 0), phase = medB("phase");
    var pmus = isFinite(medB("pmus")) ? medB("pmus") : (sim.basePmax || 6);
    var etco2 = 38;
    if (sim.capno && sim.capno.length) {
      var mx = 0, i0 = Math.max(0, sim.capno.length - Math.round(12 * sim.fs));
      for (var i = i0; i < sim.capno.length; i++) if (sim.capno[i] > mx) mx = sim.capno[i];
      if (mx > 5) etco2 = mx;
    }
    var hr = p.heart_rate_bpm || 68, rsa = p.rsa_amp_bpm || 0;
    if (sim.beats && sim.beats.length >= 3) {
      var hrT = [], hrV = [];
      for (var j = 1; j < sim.beats.length; j++) {
        var d = sim.beats[j] - sim.beats[j - 1];
        if (d > 0.3 && d < 2.2) { hrT.push(0.5 * (sim.beats[j] + sim.beats[j - 1])); hrV.push(60 / d); }
      }
      if (hrV.length) {
        hr = S.median(hrV.slice(-12));
        var swings = normal.map(function (b) {
          var t0 = b.lo / sim.fs, t1 = b.hi / sim.fs, lo = Infinity, hi = -Infinity, cnt = 0;
          for (var u = 0; u < hrT.length; u++) if (hrT[u] >= t0 && hrT[u] <= t1) { lo = Math.min(lo, hrV[u]); hi = Math.max(hi, hrV[u]); cnt++; }
          return cnt >= 2 ? hi - lo : NaN;
        }).filter(isFinite);
        if (swings.length) rsa = S.median(swings);
      }
    }
    var clippedNow = false, clipCount = 0;
    if (sim.clipped) {
      var c0 = Math.max(0, sim.clipped.length - Math.round(10 * sim.fs));
      for (var c = c0; c < sim.clipped.length; c++) if (sim.clipped[c]) clipCount++;
      clippedNow = clipCount > Math.round(0.08 * sim.fs);
    }
    var looseNow = !!(sim.looseWindows && sim.looseWindows.length);
    var occNow = !!(sim.obstructiveWindows && sim.obstructiveWindows.length);
    var peSpan = sim.mriSub && sim.mriSub.length ? spanOf(sim.mriSub) : [-0.4, 0.4];
    var peAmp = 0.5 * (peSpan[1] - peSpan[0]);
    var aliased = (p.mri_tr_s || 1.5) > 0 && rr > (30 / (p.mri_tr_s || 1.5));
    var boldSpan = sim.bold && sim.bold.length ? spanOf(sim.bold) : [-0.2, 0.2];
    var boldPeak = Math.max(Math.abs(boldSpan[0]), Math.abs(boldSpan[1]));
    var lastK = Math.max(0, (sim.n || 1) - 1);
    var spo2 = (sim.spo2 && sim.spo2.length) ? sim.spo2[Math.min(lastK, sim.spo2.length - 1)] : 97;
    var pao2 = (sim.pao2 && sim.pao2.length) ? sim.pao2[Math.min(lastK, sim.pao2.length - 1)] : 88;
    var sbp = (sim.bpSbp && sim.bpSbp.length) ? sim.bpSbp[Math.min(lastK, sim.bpSbp.length - 1)] : (p.bp_sbp_mmhg || 119);
    var dbp = (sim.bpDbp && sim.bpDbp.length) ? sim.bpDbp[Math.min(lastK, sim.bpDbp.length - 1)] : (p.bp_dbp_mmhg || 61);
    var map = (sim.bpMap && sim.bpMap.length) ? sim.bpMap[Math.min(lastK, sim.bpMap.length - 1)] : 84;
    var paco2 = (sim.paco2 && sim.paco2.length) ? sim.paco2[Math.min(lastK, sim.paco2.length - 1)] : 38;
    var ppgLevel = 0.5;
    if (sim.ppg && sim.ppg.length) {
      var pr = spanOf(sim.ppg);
      ppgLevel = clamp((sim.ppg[lastK] - pr[0]) / Math.max(1e-6, pr[1] - pr[0]), 0.08, 1);
    }
    // Pulse transit time (ECG R wave to pleth pulse) and its within-breath swing, straight from the beat model.
    var ptt = NaN, pttSwing = NaN, pav = NaN, pt = sim.pulseTransit, pa = sim.pulseAmp, bt = sim.beats || [];
    if (pt && pt.length && pt.length === bt.length) {
      ptt = S.median(Array.prototype.slice.call(pt, -8));
      var swings2 = [], avs = [];
      normal.forEach(function (b) {
        var t0 = b.lo / sim.fs, t1 = b.hi / sim.fs, lo = Infinity, hi = -Infinity, alo = Infinity, ahi = -Infinity, cnt = 0;
        for (var u = 0; u < bt.length; u++) if (bt[u] >= t0 && bt[u] <= t1) {
          lo = Math.min(lo, pt[u]); hi = Math.max(hi, pt[u]);
          if (pa) { alo = Math.min(alo, pa[u]); ahi = Math.max(ahi, pa[u]); }
          cnt++;
        }
        if (cnt >= 2) { swings2.push(hi - lo); if (pa) avs.push(200 * (ahi - alo) / (ahi + alo)); }
      });
      if (swings2.length) pttSwing = S.median(swings2);
      if (avs.length) pav = S.median(avs);
    }
    return { rr: rr, vt: vt, ve: ve, tptef: tptef, vee: vee, phase: phase, pmus: pmus, etco2: etco2,
      hr: hr, rsa: rsa, ptt: ptt, pttSwing: pttSwing, pav: pav, spo2: spo2, pao2: pao2, sbp: sbp, dbp: dbp, map: map, paco2: paco2,
      clipped: clippedNow, loose: looseNow, occ: occNow,
      peAmp: peAmp, aliased: aliased, boldPeak: boldPeak, ppgLevel: ppgLevel, tr: p.mri_tr_s || 1.5, hp: p.ac_highpass_hz || 0.05 };
  }
  var PTT_TIP = "Pulse transit time: ECG R wave to the modelled pleth pulse. Inspiratory effort lengthens it; Mayer waves shorten it.";

  // Mini device SVG icons for the Lab multi-instrument left dock.
  var ICONS = {
    pft: '<svg viewBox="0 0 36 32" aria-hidden="true"><rect x="4" y="8" width="16" height="8" rx="2" fill="#e2e8f0" stroke="#007a70" stroke-width="1.4"/><rect x="18" y="6" width="12" height="12" rx="3" fill="#fff" stroke="#007a70" stroke-width="1.4"/><rect x="21" y="18" width="6" height="11" rx="2" fill="#cbd5e1" stroke="#475569" stroke-width="1.2"/></svg>',
    psg: '<svg viewBox="0 0 36 32" aria-hidden="true"><rect x="3" y="5" width="30" height="22" rx="3" fill="#f8fafc" stroke="#475569" stroke-width="1.4"/><circle cx="10" cy="12" r="2" fill="#1d4ed8"/><circle cx="18" cy="12" r="2" fill="#0284c7"/><circle cx="26" cy="12" r="2" fill="#0f766e"/><circle cx="10" cy="20" r="2" fill="#334155"/><circle cx="18" cy="20" r="2" fill="#334155"/><circle cx="26" cy="20" r="2" fill="#334155"/></svg>',
    mri: '<svg viewBox="0 0 36 32" aria-hidden="true"><circle cx="18" cy="16" r="12" fill="#e2e8f0" stroke="#334155" stroke-width="1.4"/><circle cx="18" cy="16" r="7" fill="#131a24" stroke="#38bdf8" stroke-width="1.3"/><rect x="12" y="18" width="12" height="3" rx="1" fill="#94a3b8"/></svg>',
    capno: '<svg viewBox="0 0 36 32" aria-hidden="true"><rect x="2" y="4" width="32" height="24" rx="4" fill="#f1f5f9" stroke="#1e3a5f" stroke-width="1.6"/><rect x="5" y="7" width="26" height="16" rx="2" fill="#080d13"/><rect x="7" y="9" width="6" height="5" fill="#f97316"/><rect x="15" y="9" width="6" height="5" fill="#22c55e"/><rect x="23" y="9" width="6" height="5" fill="#a855f7"/><path d="M7,20 L12,20 L13,16 L18,16 L19,20 L25,20 L26,16 L29,16" fill="none" stroke="#84cc16" stroke-width="1.2"/></svg>',
    bedside: '<svg viewBox="0 0 36 32" aria-hidden="true"><rect x="2" y="4" width="32" height="23" rx="3" fill="#1e293b" stroke="#475569" stroke-width="1.4"/><rect x="5" y="7" width="26" height="16" rx="1" fill="#070b10"/><path d="M7,16 L11,16 L13,10 L15,20 L17,14 L19,16 L24,16" fill="none" stroke="#2ef06a" stroke-width="1.4"/><circle cx="27" cy="11" r="2" fill="#2ef06a"/></svg>',
    ox: '<svg viewBox="0 0 36 32" aria-hidden="true"><rect x="7" y="3" width="22" height="26" rx="6" fill="#f1f5f9" stroke="#1e3a5f" stroke-width="1.6"/><rect x="10" y="6" width="16" height="18" rx="3" fill="#080d13"/><path d="M12,20 Q15,14 18,19 Q21,14 24,19" fill="none" stroke="#29d3f5" stroke-width="1.4"/><rect x="12" y="9" width="7" height="4" rx="1" fill="#29d3f5"/></svg>',
    meg: '<svg viewBox="0 0 36 32" aria-hidden="true"><path d="M8,24 C8,8 28,8 28,24 Z" fill="#e2e8f0" stroke="#334155" stroke-width="1.4"/><rect x="13" y="3" width="10" height="6" rx="2" fill="#cbd5e1" stroke="#334155" stroke-width="1.2"/><circle cx="18" cy="17" r="2" fill="#38bdf8"/></svg>'
  };

  // Per-channel instrument theme mapping
  var META = {
    flow:     { fam: "pft",     icon: "pft",     spec: "PFT \u00b7 L/s",          bg: "#f6fbfa", grid: "#d8ece9", ink: "#007a70", sweep: false, fill: "rgba(1,207,186,0.16)" },
    volume:   { fam: "pft",     icon: "pft",     spec: "PFT \u00b7 Volume L",    bg: "#f6fbfa", grid: "#d8ece9", ink: "#0f766e", sweep: false },
    pressure: { fam: "psg",     icon: "psg",     spec: "PSG \u00b7 0.1\u201315 Hz", bg: "#ffffff", grid: "#e3eaf2", ink: "#1d4ed8", sweep: false },
    therm:    { fam: "psg",     icon: "psg",     spec: "PSG \u00b7 0.03\u201315 Hz", bg: "#ffffff", grid: "#e3eaf2", ink: "#0f766e", sweep: false },
    bands:    { fam: "psg",     icon: "psg",     spec: "PSG \u00b7 RIP DC\u201315 Hz", bg: "#ffffff", grid: "#e3eaf2", ink: "#1d4ed8", ink2: "#0284c7", sweep: false },
    bandsum:  { fam: "psg",     icon: "psg",     spec: "PSG \u00b7 RIP Sum L",   bg: "#ffffff", grid: "#e3eaf2", ink: "#2563eb", sweep: false },
    belt:     { fam: "mri",     icon: "mri",     spec: "PMU \u00b7 AC Belt",     bg: "#111822", grid: "#1f2c3c", ink: "#38bdf8", sweep: true },
    mri:      { fam: "mri",     icon: "mri",     spec: "MRI \u00b7 \u0394B\u2080 mm", bg: "#111822", grid: "#1f2c3c", ink: "#2dd4bf", ink2: "#fb923c", sweep: false },
    bold:     { fam: "mri",     icon: "mri",     spec: "fMRI \u00b7 BOLD %",     bg: "#111822", grid: "#1f2c3c", ink: "#c084fc", sweep: false },
    capno:    { fam: "capno",   icon: "capno",   spec: "Capno \u00b7 mmHg",      bg: "#080d13", grid: "#17212d", ink: "#a3e635", sweep: true, fill: "rgba(163,230,53,0.18)" },
    ecg:      { fam: "bedside", icon: "bedside", spec: "Lead II \u00b7 mV",      bg: "#080d13", grid: "#15221a", ink: "#2ef06a", sweep: true },
    ppg:      { fam: "ox",      icon: "ox",      spec: "Pleth \u00b7 660/940nm", bg: "#080d13", grid: "#12242d", ink: "#29d3f5", sweep: true },
    bp:       { fam: "bedside", icon: "bedside", spec: "ART \u00b7 mmHg",        bg: "#080d13", grid: "#261417", ink: "#f87171", ink2: "rgba(254,202,202,0.55)", sweep: true },
    spo2:     { fam: "ox",      icon: "ox",      spec: "SpO\u2082 \u00b7 %",    bg: "#080d13", grid: "#12242d", ink: "#38bdf8", sweep: false },
    imped:    { fam: "bedside", icon: "bedside", spec: "Resp \u00b7 50 kHz",     bg: "#080d13", grid: "#17212d", ink: "#e2eefb", sweep: true },
    effort:   { fam: "daq",     icon: "psg",     spec: "Drive \u00b7 cmH\u2082O", bg: "#131922", grid: "#242f3f", ink: "#f5c542", sweep: false },
    megAp:    { fam: "meg",     icon: "meg",     spec: "cHPI \u00b7 AP mm",      bg: "#131922", grid: "#242f3f", ink: "#7dd3fc", sweep: false },
    megPitch: { fam: "meg",     icon: "meg",     spec: "cHPI \u00b7 Pitch \u00b0", bg: "#131922", grid: "#242f3f", ink: "#93c5fd", sweep: false }
  };

  // Draw one authentic monitor waveform canvas (supports erase-bar sweep or continuous scroll).
  function drawMonitorCanvas(cv, k, sim, t0, span, opts) {
    if (!cv || !cv.parentElement) return;
    var o = opts || {}, m = o.meta || META[k] || META.flow;
    var W = Math.max(180, Math.round(cv.parentElement.clientWidth || 400)), H = o.height || 86;
    var ctx = PL.setup(cv, W, H);
    var padL = o.hideY ? 6 : 36, padR = 6, padT = 8, padB = o.showX ? 18 : 6;
    var box = { l: padL, r: W - padR, t: padT, b: H - padB };
    var dark = m.bg.charAt(1) === "0" || m.bg.charAt(1) === "1";

    // Screen background & grid
    ctx.fillStyle = m.bg; ctx.fillRect(0, 0, W, H);
    var off = sim.labelOffset || 0, stepX = o.gridStep || (m.fam === "psg" ? 5 : PL.timeStep(span));
    function X(t) { return box.l + (t - t0) / Math.max(1e-6, span) * (box.r - box.l); }
    ctx.lineWidth = 1;
    for (var s = Math.ceil((t0 + off) / stepX - 1e-9) * stepX; s <= t0 + off + span + 1e-9; s += stepX) {
      var px = Math.round(X(s - off)) + 0.5;
      if (px < box.l || px > box.r) continue;
      ctx.strokeStyle = m.grid; ctx.beginPath(); ctx.moveTo(px, box.t); ctx.lineTo(px, box.b); ctx.stroke();
      if (o.showX && px > box.l + 12 && px < box.r - 12) {
        ctx.fillStyle = dark ? "#7b8fa6" : "#64748b"; ctx.font = "10px " + T.sans; ctx.textAlign = "center";
        ctx.fillText(String(+s.toFixed(0)), px, H - 4);
      }
    }

    // Build series using PhrenicLabPlots
    var ser = LP.stripSeries(k, sim);
    var allS = ser.main.slice();
    var r = PL.rangeVis(allS, t0, t0 + span);
    if (k === "capno" || k === "volume") r[0] = Math.min(0, r[0]);
    if (k === "flow") { var mx = Math.max(Math.abs(r[0]), Math.abs(r[1]), 0.3); r = [-mx, mx]; }
    if (ser.rail !== undefined) r[1] = Math.max(r[1], ser.rail);
    if (o.steady) r = o.steady(k, r);
    var pad = (r[1] - r[0]) * 0.10, lo = r[0] - pad, hi = r[1] + pad;
    function Y(v) { return box.b - (v - lo) / Math.max(1e-6, hi - lo) * (box.b - box.t); }

    // Horizontal gridlines & optional Y ticks
    var yt = PL.niceTicks(r[0], r[1], 3), ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    yt.forEach(function (v) {
      var py = Math.round(Y(v)) + 0.5;
      if (py < box.t + 2 || py > box.b - 2) return;
      ctx.strokeStyle = m.grid; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      if (!o.hideY) {
        ctx.fillStyle = dark ? "#7b8fa6" : "#64748b"; ctx.font = "10px " + T.sans; ctx.textAlign = "right";
        ctx.fillText(PL.tickText(v, ys), box.l - 4, py + 3.5);
      }
    });

    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    // Event spans (clipping, apnoea, loose strap)
    LP.eventSpans(sim, k === "belt").forEach(function (sp) {
      if (sp.b < t0 || sp.a > t0 + span) return;
      var x0 = X(Math.max(t0, sp.a)), x1 = X(Math.min(t0 + span, sp.b));
      ctx.fillStyle = sp.label === "Rail clipped" || sp.label === "Loose strap" ? "rgba(240,100,56,0.22)" :
        sp.label === "Obstructive apnoea" ? "rgba(239,68,68,0.14)" : (dark ? "rgba(255,255,255,0.06)" : "rgba(11,30,51,0.06)");
      ctx.fillRect(x0, box.t, Math.max(2, x1 - x0), box.b - box.t);
    });
    // ADC ceiling rail line for belt
    if (ser.rail !== undefined) {
      ctx.strokeStyle = "#f59e0b"; ctx.setLineDash([5, 4]); ctx.lineWidth = 1.2;
      ctx.beginPath(); ctx.moveTo(box.l, Y(ser.rail)); ctx.lineTo(box.r, Y(ser.rail)); ctx.stroke(); ctx.setLineDash([]);
    }
    // Zero line for flow
    if (k === "flow" && lo < 0 && hi > 0) {
      ctx.strokeStyle = "#94a3b8"; ctx.setLineDash([3, 3]); ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(box.l, Y(0)); ctx.lineTo(box.r, Y(0)); ctx.stroke(); ctx.setLineDash([]);
    }

    // Synchronised erase-bar sweep in Live mode for bedside/capno/belt monitors
    var doSweep = !!(sim.live && m.sweep && o.allowSweep !== false);
    var sweepX = null, gapW = Math.max(10, (box.r - box.l) * 0.04);
    if (doSweep) {
      var headAbs = off + t0 + span;
      var phase = ((headAbs % span) + span) % span;
      sweepX = box.l + (phase / span) * (box.r - box.l);
    }

    // Draw waveforms in authentic hardware colours
    ser.main.forEach(function (sr, idx) {
      var col = o.colorOverride || (idx === 1 && m.ink2 ? m.ink2 : m.ink);
      var copy = Object.assign({}, sr, { color: col, width: sr.width || (k === "ecg" ? 1.35 : 1.75) });
      if (doSweep && !sr.dots) {
        // Map absolute sample timestamps modulo span onto the fixed sweep x-axis
        var t = sr.t, y = sr.y, n = t.length, lastPx = null;
        ctx.save(); ctx.strokeStyle = col; ctx.lineWidth = copy.width; ctx.lineJoin = "round";
        if (copy.dash) ctx.setLineDash(copy.dash);
        ctx.beginPath();
        var started = false;
        for (var i = 0; i < n; i++) {
          if (t[i] < t0 || t[i] > t0 + span) continue;
          var absT = off + t[i], sx = box.l + (((absT % span) + span) % span) / span * (box.r - box.l);
          // Hide samples inside the dark erase-bar ahead of the write head
          var ahead = (sx - sweepX + (box.r - box.l)) % (box.r - box.l);
          if (ahead > 0.5 && ahead < gapW) { started = false; lastPx = null; continue; }
          if (lastPx !== null && Math.abs(sx - lastPx) > 25) started = false;
          if (!started) { ctx.moveTo(sx, Y(y[i])); started = true; } else ctx.lineTo(sx, Y(y[i]));
          lastPx = sx;
        }
        ctx.stroke(); ctx.restore();
      } else {
        if (m.fill && idx === 0 && !sr.dots) {
          var baseY = k === "flow" ? Y(0) : Y(Math.max(0, lo));
          ctx.save(); ctx.fillStyle = m.fill; ctx.beginPath();
          var i0 = PL.firstAt(sr.t, t0), i1 = Math.min(sr.t.length - 1, PL.firstAt(sr.t, t0 + span));
          if (i1 > i0) {
            ctx.moveTo(X(sr.t[i0]), baseY);
            for (var fi = i0; fi <= i1; fi++) {
              var vy = k === "flow" ? Math.min(baseY, Y(sr.y[fi])) : Y(sr.y[fi]);
              ctx.lineTo(X(sr.t[fi]), vy);
            }
            ctx.lineTo(X(sr.t[i1]), baseY); ctx.closePath(); ctx.fill();
          }
          ctx.restore();
        }
        PL.drawSeries(ctx, copy, X, Y);
      }
    });

    if (doSweep && sweepX !== null) {
      ctx.fillStyle = m.bg; ctx.fillRect(sweepX + 1, box.t, gapW, box.b - box.t);
      ctx.strokeStyle = "rgba(255,255,255,0.55)"; ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.moveTo(sweepX, box.t); ctx.lineTo(sweepX, box.b); ctx.stroke();
    }
    // Optional shared vertical inspection cursor
    if (o.hoverXFrac !== null && o.hoverXFrac !== undefined && !doSweep) {
      var hx = box.l + o.hoverXFrac * (box.r - box.l);
      ctx.strokeStyle = "rgba(180,83,240,0.75)"; ctx.lineWidth = 1.2;
      ctx.beginPath(); ctx.moveTo(hx, box.t); ctx.lineTo(hx, box.b); ctx.stroke();
    }
    ctx.restore();
  }

  // Right-hand telemetry faceplate markup for one Lab sensor row (Design B)
  function faceplateHTML(k) {
    if (k === "flow") return '<div class="fp fp-pft"><div class="fp-h">Spirometer</div><div class="fp-row"><span>VT</span><b data-m="vt">–</b><small>L</small></div><div class="fp-row"><span>VE</span><b data-m="ve">–</b><small>L/m</small></div></div>';
    if (k === "volume") return '<div class="fp fp-pft"><div class="fp-h">Lung volume</div><div class="fp-row"><span>VT</span><b data-m="vt">–</b><small>L</small></div><div class="fp-row"><span>Vee</span><b data-m="vee">–</b><small>L</small></div></div>';
    if (k === "bands" || k === "bandsum") return '<div class="fp fp-psg"><div class="fp-h">PSG (RIP)</div><div class="fp-big" data-m="ripState">IN PHASE</div><div class="fp-sub" data-m="phase">–</div></div>';
    if (k === "pressure" || k === "therm") return '<div class="fp fp-psg"><div class="fp-h">PSG Airflow</div><div class="fp-big" data-m="apnState">PATENT</div><div class="fp-sub" data-m="rr">– /min</div></div>';
    if (k === "belt") return '<div class="fp fp-mri"><div class="fp-h">MRI PMU</div><div class="fp-led ok" data-m="beltLed">IN RANGE</div><div class="fp-sub" data-m="hp">HP 0.05 Hz</div></div>';
    if (k === "mri") return '<div class="fp fp-mri"><div class="fp-h">MRI \u0394B\u2080</div><div class="fp-led ok" data-m="nyqLed">NYQUIST OK</div><div class="fp-sub" data-m="mriInfo">TR 1.50 s</div></div>';
    if (k === "bold") return '<div class="fp fp-mri"><div class="fp-h">fMRI BOLD</div><div class="fp-big lav" data-m="boldPeak">–</div><div class="fp-sub" data-m="trOnly">TR 1.50 s</div></div>';
    if (k === "capno") return '<div class="fp fp-ls"><div class="fp-ls-bars"><span class="b-g">15\u25b255</span><span class="b-v">6\u25b228</span></div><div class="fp-ls-nums"><div><small>EtCO\u2082</small><b class="c-g" data-m="etco2">38</b></div><div><small>RR</small><b class="c-v" data-m="rrInt">14</b></div></div></div>';
    if (k === "ecg") return '<div class="fp fp-bed"><div class="fp-h">ECG Lead II</div><div class="fp-hr"><span class="hr-heart">\u2665</span><b data-m="hr">68</b><small>bpm</small></div><div class="fp-sub" data-m="rsa">RSA 3.0</div></div>';
    if (k === "ppg") return '<div class="fp fp-ox"><div class="fp-ox-l"><div title="' + PTT_TIP + '"><small>PTT ms</small><b class="c-c" data-m="ptt">\u2013</b></div><div><small>SpO\u2082</small><b class="c-g" data-m="spo2">97%</b></div></div><div class="fp-pbar"><i data-m="pbar"></i></div></div>';
    if (k === "bp") return '<div class="fp fp-bed"><div class="fp-h">Arterial BP</div><div class="fp-hr" style="color:#f87171"><b data-m="bpSysDia">119/61</b></div><div class="fp-sub" data-m="bpMap">MAP 84 mmHg</div></div>';
    if (k === "spo2") return '<div class="fp fp-ox"><div class="fp-ox-l"><div><small>SpO\u2082 %</small><b class="c-c" data-m="spo2Num">97</b></div><div><small>PaO\u2082</small><b class="c-g" data-m="pao2">88</b></div></div></div>';
    if (k === "imped") return '<div class="fp fp-bed"><div class="fp-h">Impedance</div><div class="fp-hr white"><b data-m="rrInt">14</b><small>/min</small></div><div class="fp-sub">50 kHz</div></div>';
    if (k === "effort") return '<div class="fp fp-daq"><div class="fp-h">Neural drive</div><div class="fp-big gold" data-m="pmus">–</div><div class="fp-sub">peak P_mus</div></div>';
    return '<div class="fp fp-daq"><div class="fp-h">MEG cHPI</div><div class="fp-big cyan" data-m="rr">–</div><div class="fp-sub">293 Hz coils</div></div>';
  }

  function updateFaceplate(row, m) {
    function set(key, txt) { var el = row.querySelector('[data-m="' + key + '"]'); if (el) el.textContent = txt; }
    set("vt", f1(m.vt, 2)); set("ve", f1(m.ve, 1)); set("vee", f1(m.vee, 2));
    set("rr", f1(m.rr, 1) + " /min"); set("rrInt", String(Math.round(m.rr)));
    set("etco2", String(Math.round(m.etco2))); set("hr", String(Math.round(m.hr)));
    set("rsa", "RSA " + f1(m.rsa, 1) + " bpm"); set("ptt", f1(m.ptt, 0));
    set("spo2", Math.round(m.spo2) + "%"); set("spo2Num", String(Math.round(m.spo2)));
    set("pao2", Math.round(m.pao2) + " mmHg");
    set("bpSysDia", Math.round(m.sbp) + "/" + Math.round(m.dbp));
    set("bpMap", "MAP " + Math.round(m.map) + " mmHg");
    set("phase", isFinite(m.phase) ? f1(m.phase, 0) + "\u00b0 phase" : "DC\u201315 Hz");
    set("hp", "HP " + f1(m.hp, 2) + " Hz");
    set("mriInfo", "TR " + f1(m.tr, 2) + " s \u00b7 \u00b1" + f1(m.peAmp, 2) + " mm");
    set("trOnly", "TR " + f1(m.tr, 2) + " s");
    set("boldPeak", "\u00b1" + f1(m.boldPeak, 2) + "%");
    set("pmus", f1(m.pmus, 1) + " cmH\u2082O");
    var ripS = row.querySelector('[data-m="ripState"]');
    if (ripS) { ripS.textContent = m.occ ? "PARADOX" : "SYNCHRONY"; ripS.classList.toggle("alert", m.occ); }
    var apnS = row.querySelector('[data-m="apnState"]');
    if (apnS) { apnS.textContent = m.occ ? "APNOEA" : "PATENT"; apnS.classList.toggle("alert", m.occ); }
    var bLed = row.querySelector('[data-m="beltLed"]');
    if (bLed) {
      bLed.textContent = m.loose ? "LOOSE STRAP" : m.clipped ? "RAIL CLIP" : "IN RANGE";
      bLed.className = "fp-led " + (m.loose ? "err" : m.clipped ? "warn" : "ok");
    }
    var nLed = row.querySelector('[data-m="nyqLed"]');
    if (nLed) {
      nLed.textContent = m.aliased ? "ALIASED" : "NYQUIST OK";
      nLed.className = "fp-led " + (m.aliased ? "warn" : "ok");
    }
    var pbar = row.querySelector('[data-m="pbar"]');
    if (pbar) pbar.style.height = Math.round(m.ppgLevel * 100) + "%";
  }

  // ------------------------------------------------------------------
  // LAB: Design B time-aligned multi-instrument bench
  // ------------------------------------------------------------------
  var labHoverX = null;
  function drawLabBench(host, sim, t0, span, opts) {
    if (!host) return;
    var o = opts || {}, keys = o.keys || [], sig = keys.join(",");
    if (host.dataset.sig !== sig) {
      host.dataset.sig = sig;
      if (!keys.length) { host.innerHTML = '<p class="note">Tick one or more sensors to open their instrument monitors.</p>'; return; }
      host.innerHTML = keys.map(function (k, idx) {
        var st = LP.STRIPS[k], m = META[k] || META.flow;
        return '<div class="mon-row fam-' + m.fam + '" data-k="' + k + '">' +
          '<div class="mon-dock">' +
            '<div class="mon-ico">' + (ICONS[m.icon] || ICONS.psg) + '</div>' +
            '<div class="mon-meta"><strong>' + st.name + '</strong><span>' + m.spec + '</span></div>' +
            '<div class="mon-act">' +
              '<button type="button" data-act="up" title="Move up"' + (idx === 0 ? " disabled" : "") + '>\u2191</button>' +
              '<button type="button" data-act="dn" title="Move down"' + (idx === keys.length - 1 ? " disabled" : "") + '>\u2193</button>' +
              '<button type="button" data-act="hide" title="Hide sensor">\u00d7</button>' +
            '</div>' +
          '</div>' +
          '<div class="mon-screen"><canvas role="img" aria-label="' + st.name + ' instrument monitor"></canvas></div>' +
          faceplateHTML(k) +
        '</div>';
      }).join("") + '<div class="mon-axis"><span></span><span id="monAxisLbl">Shared time axis (' + span + ' s)</span><span></span></div>';
      host.querySelectorAll(".mon-row").forEach(function (row) {
        var k = row.dataset.k;
        row.addEventListener("pointerenter", function () { if (o.onHover) o.onHover(k); });
        row.addEventListener("pointerleave", function () { labHoverX = null; if (o.onHover) o.onHover(null); });
        row.querySelector(".mon-screen").addEventListener("pointermove", function (e) {
          var rc = e.currentTarget.getBoundingClientRect();
          labHoverX = clamp((e.clientX - rc.left - 36) / Math.max(1, rc.width - 42), 0, 1);
        });
        row.querySelectorAll("[data-act]").forEach(function (btn) {
          btn.addEventListener("click", function () { if (o.onAction) o.onAction(btn.dataset.act, k); });
        });
      });
    }
    var met = liveMetrics(sim);
    var rows = host.querySelectorAll(".mon-row");
    rows.forEach(function (row, i) {
      var k = row.dataset.k;
      drawMonitorCanvas(row.querySelector("canvas"), k, sim, t0, span, {
        height: 88, showX: i === rows.length - 1, steady: o.steady, hoverXFrac: labHoverX, allowSweep: false
      });
      updateFaceplate(row, met);
    });
    var ax = host.querySelector("#monAxisLbl");
    if (ax) ax.textContent = "Shared time axis (" + span + " s) \u00b7 all instruments vertically time-aligned";
  }

  // ------------------------------------------------------------------
  // EXPLORE: Five authentic physical hardware enclosures
  // ------------------------------------------------------------------
  function buildExploreShell(host, storyId) {
    host.dataset.story = storyId;
    if (storyId === "bedside") {
      host.innerHTML =
        '<div class="hw-lifesense">' +
          '<div class="hw-ls-bezel">' +
            '<div class="hw-ls-top"><span class="hw-ls-title">ANAESTHESIA / ICU MULTIPARAMETER MONITOR</span><span class="hw-ls-btns"><i class="led-g"></i><span class="hw-btn">\u23fb</span><span class="hw-btn">\u2600</span></span></div>' +
            '<div class="hw-ls-screen">' +
              '<div class="hw-ls-tiles">' +
                '<div class="ls-tile t-or"><div class="ls-lim">\u25bc 50 &nbsp; \u25b2 120</div><div class="ls-lbl"><span>PR</span><span>BPM</span></div><div class="ls-val" data-em="hr">68</div></div>' +
                '<div class="ls-tile t-cy"><div class="ls-lim" data-em="pao2">PaO\u2082 88</div><div class="ls-lbl"><span>SpO\u2082</span><span>%</span></div><div class="ls-val" data-em="spo2Num">97</div></div>' +
                '<div class="ls-tile t-gr"><div class="ls-lim">\u25bc 15 &nbsp; \u25b2 55</div><div class="ls-lbl"><span>EtCO\u2082</span><span>mmHg</span></div><div class="ls-val" data-em="etco2">38</div></div>' +
                '<div class="ls-tile t-rd"><div class="ls-lim" data-em="bpMap">MAP 84</div><div class="ls-lbl"><span>ART BP</span><span>mmHg</span></div><div class="ls-val ls-bp" data-em="bpSysDia">119/61</div></div>' +
              '</div>' +
              '<div class="hw-ls-waves">' +
                '<div class="hw-wave-row"><span class="w-lbl c-gr">CO\u2082</span><div class="w-cv"><canvas data-ek="capno"></canvas></div></div>' +
                '<div class="hw-wave-row"><span class="w-lbl c-rd">ART</span><div class="w-cv"><canvas data-ek="bp"></canvas></div></div>' +
                '<div class="hw-wave-row"><span class="w-lbl c-eg">ECG II</span><div class="w-cv"><canvas data-ek="ecg"></canvas></div></div>' +
              '</div>' +
            '</div>' +
          '</div>' +
        '</div>';
    } else if (storyId === "pulmonary") {
      host.innerHTML =
        '<div class="hw-pft">' +
          '<div class="hw-pft-top"><span>CLINICAL SPIROMETRY &amp; CAPNOGRAPHY CONSOLE</span><span class="hw-pft-pill">ATS/ERS LIVE</span></div>' +
          '<div class="hw-pft-screen">' +
            '<div class="hw-pft-upper">' +
              '<div class="hw-pft-loop"><div class="pft-sub">Flow\u2013Volume Loop</div><canvas id="exPftLoop"></canvas></div>' +
              '<div class="hw-pft-tiles">' +
                '<div class="pft-t"><span>VT</span><b data-em="vt">0.50</b><small>L</small></div>' +
                '<div class="pft-t"><span>tPTEF/Te</span><b data-em="tptef">0.30</b><small>ratio</small></div>' +
                '<div class="pft-t"><span>Vee</span><b data-em="vee">0.00</b><small>L</small></div>' +
                '<div class="pft-t"><span>EtCO\u2082</span><b data-em="etco2">38</b><small>mmHg</small></div>' +
              '</div>' +
            '</div>' +
            '<div class="hw-wave-row"><span class="w-lbl c-cy">FLOW</span><div class="w-cv"><canvas data-ek="flow"></canvas></div></div>' +
            '<div class="hw-wave-row"><span class="w-lbl c-gr">CO\u2082</span><div class="w-cv"><canvas data-ek="capno"></canvas></div></div>' +
          '</div>' +
        '</div>';
    } else if (storyId === "sleep") {
      host.innerHTML =
        '<div class="hw-psg">' +
          '<div class="hw-psg-bar"><span>PSG MONTAGE \u00b7 60 s EPOCH \u00b7 SpO\u2082 <b data-em="spo2">97%</b></span><span class="psg-flag" data-em="apnBanner">NORMAL BREATHING</span></div>' +
          '<div class="hw-psg-rows">' +
            '<div class="psg-r"><div class="psg-ch"><strong>Nasal Press</strong><span>0.1\u201315 Hz</span></div><div class="w-cv"><canvas data-ek="pressure"></canvas></div></div>' +
            '<div class="psg-r"><div class="psg-ch"><strong>Thermistor</strong><span>0.03\u201315 Hz</span></div><div class="w-cv"><canvas data-ek="therm"></canvas></div></div>' +
            '<div class="psg-r"><div class="psg-ch"><strong>Thorax / Abd</strong><span>RIP DC\u201315 Hz</span></div><div class="w-cv"><canvas data-ek="bands"></canvas></div></div>' +
            '<div class="psg-r"><div class="psg-ch"><strong>SpO\u2082 (%)</strong><span>12 s delay</span></div><div class="w-cv"><canvas data-ek="spo2"></canvas></div></div>' +
          '</div>' +
        '</div>';
    } else if (storyId === "mri") {
      host.innerHTML =
        '<div class="hw-mri">' +
          '<div class="hw-mri-top"><span>MRI SCANNER PMU &amp; FIELD CONSOLE</span><span class="fp-led ok" data-em="beltLed">IN RANGE</span></div>' +
          '<div class="hw-mri-strip"><div class="mri-sh"><span>PMU RESP BELT</span><span data-em="rr">14.0 /min</span></div><div class="w-cv"><canvas data-ek="belt"></canvas></div></div>' +
          '<div class="hw-mri-strip"><div class="mri-sh"><span>MRI \u0394B\u2080 PE SHIFT</span><span data-em="mriInfo">TR 1.50 s</span></div><div class="w-cv"><canvas data-ek="mri"></canvas></div></div>' +
          '<div class="hw-mri-strip"><div class="mri-sh"><span>BOLD CO\u2082 WAVE</span><span data-em="boldPeak">\u00b10.2%</span></div><div class="w-cv"><canvas data-ek="bold"></canvas></div></div>' +
        '</div>';
    } else {
      host.innerHTML =
        '<div class="hw-wear">' +
          '<div class="hw-watch">' +
            '<div class="hw-watch-top"><span class="w-bpm"><b data-em="hr">68</b> <small>BPM</small></span><span class="w-rsa">RSA <b data-em="rsaNum">6.0</b></span></div>' +
            '<div class="hw-watch-cv"><canvas data-ek="ecg"></canvas></div>' +
          '</div>' +
          '<div class="hw-ox">' +
            '<div class="hw-ox-screen">' +
              '<div class="hw-ox-top">' +
                '<div class="ox-nums"><div><small>SpO\u2082 %</small><b class="c-c" data-em="spo2Num">97</b></div><div title="' + PTT_TIP + '"><small>PTT ms</small><b class="c-v" data-em="ptt">\u2013</b></div><div><small>PR bpm</small><b class="c-g" data-em="hr">68</b></div></div>' +
                '<div class="ox-bar"><i data-em="pbar"></i></div>' +
              '</div>' +
              '<div class="hw-ox-cv"><canvas data-ek="ppg"></canvas></div>' +
            '</div>' +
          '</div>' +
        '</div>';
    }
  }

  function drawExploreMonitor(host, storyId, sim, span, ranges) {
    if (!host) return;
    if (host.dataset.story !== storyId) buildExploreShell(host, storyId);
    var m = liveMetrics(sim);
    function set(key, txt) { host.querySelectorAll('[data-em="' + key + '"]').forEach(function (el) { el.textContent = txt; }); }
    set("hr", String(Math.round(m.hr))); set("ptt", f1(m.ptt, 0)); set("etco2", String(Math.round(m.etco2)));
    set("spo2", Math.round(m.spo2) + "%"); set("spo2Num", String(Math.round(m.spo2)));
    set("pao2", "PaO\u2082 " + Math.round(m.pao2) + " mmHg");
    set("bpSysDia", Math.round(m.sbp) + "/" + Math.round(m.dbp));
    set("bpMap", "MAP " + Math.round(m.map));
    set("pttSwing", "\u0394" + f1(m.pttSwing, 0) + " ms" + (isFinite(m.pav) ? " \u00b7 pleth \u00b1" + f1(m.pav / 2, 0) + "%" : "") + " / breath");
    set("rrInt", String(Math.round(m.rr))); set("rr", f1(m.rr, 1) + " /min");
    set("vt", f1(m.vt, 2)); set("tptef", f1(m.tptef, 2)); set("vee", f1(m.vee, 2));
    set("rsaNum", f1(m.rsa, 1)); set("mriInfo", "TR " + f1(m.tr, 2) + " s \u00b7 \u00b1" + f1(m.peAmp, 2) + " mm");
    set("boldPeak", "\u00b1" + f1(m.boldPeak, 2) + "%");
    var bLed = host.querySelector('[data-em="beltLed"]');
    if (bLed) { bLed.textContent = m.clipped ? "RAIL CLIP" : "IN RANGE"; bLed.className = "fp-led " + (m.clipped ? "warn" : "ok"); }
    var apn = host.querySelector('[data-em="apnBanner"]');
    if (apn) { apn.textContent = m.occ ? "OBSTRUCTIVE APNOEA" : "PATENT AIRWAY"; apn.classList.toggle("alert", m.occ); }
    var pb = host.querySelector('[data-em="pbar"]'); if (pb) pb.style.height = Math.round(m.ppgLevel * 100) + "%";

    var steady = ranges ? function (k, r) { return PL.steady(ranges, "exm_" + k, r); } : null;
    host.querySelectorAll("canvas[data-ek]").forEach(function (cv) {
      var k = cv.dataset.ek;
      var opts = { height: storyId === "wearables" ? 92 : storyId === "pulmonary" ? 74 : 84, steady: steady,
        showX: storyId === "mri" || k === "ecg" || k === "bands", allowSweep: storyId === "bedside" || storyId === "wearables" };
      if (storyId === "wearables" && k === "ecg") {
        opts.meta = { fam: "watch", bg: "#fff5f5", grid: "#f8d4d4", ink: "#dc2626", sweep: false }; opts.hideY = true; opts.showX = false;
      } else if (storyId === "wearables" && k === "ppg") { opts.hideY = true; opts.showX = false; }
      else if (storyId === "pulmonary" && k === "flow") {
        opts.meta = { fam: "pftd", bg: "#091c26", grid: "#163748", ink: "#2dd4bf", sweep: false, fill: "rgba(45,212,191,0.16)" };
      } else if (storyId === "pulmonary" && k === "capno") {
        opts.meta = { fam: "pftd", bg: "#091c26", grid: "#163748", ink: "#f5d142", sweep: false, fill: "rgba(245,209,66,0.16)" }; opts.showX = true;
      } else if (storyId === "sleep" && k === "spo2") {
        opts.meta = { fam: "psg", bg: "#ffffff", grid: "#e3eaf2", ink: "#0284c7", ink2: "#38bdf8", sweep: false }; opts.showX = true;
      }
      drawMonitorCanvas(cv, k, sim, 0, storyId === "wearables" ? Math.min(8, span) : span, opts);
    });
    // Live Flow-Volume loop inside Pulmonary PFT console
    var pftLoop = host.querySelector("#exPftLoop");
    if (pftLoop && sim.breaths) {
      var done = sim.breaths.slice(-3), curLo = done.length ? done[done.length - 1].hi : Math.max(0, sim.n - 4 * sim.fs);
      var segs = done.map(function (b) { return { xs: sim.volume, ys: sim.flow, lo: b.lo, hi: b.hi, color: "#2dd4bf", alpha: 0.35, width: 1.1 }; });
      if (sim.n - 1 > curLo) segs.push({ xs: sim.volume, ys: sim.flow, lo: curLo, hi: sim.n - 1, color: "#2dd4bf", alpha: 1, width: 1.8, dot: true });
      PL.loop(pftLoop, { height: 126, segments: segs, xLabel: "V (L)", yLabel: "Q (L/s)", xFromZero: true, steady: ranges ? [ranges, "exPftFv"] : null });
    }
  }

  root.PhrenicMonitors = { drawLabBench: drawLabBench, drawExploreMonitor: drawExploreMonitor };
})(window);
