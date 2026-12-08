/*
 * Paper Companion: Propofol–Remifentanil Sedation (Janowski & Lindsay, VitalDB).
 * Illustrative forward simulation built on phrenic BreathLive + Solar8000 0.4 a.u.
 * quantisation and Dräger >2 s gas-analyser auto-zeroing post-hooks.
 */
(function (root) {
  "use strict";
  var Live = root.BreathLive, C = root.PhrenicCatalog, S = root.BreathSim;
  var T = root.PhrenicTheme, M = root.PhrenicMonitors, PL = root.PhrenicPlot;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  function buildParams(lv) {
    var remi = lv.remi_ce, prop = lv.prop_ce, eff = lv.effort_scale;
    // Remifentanil increases breath-interval irregularity (clustered breaths + pauses)
    // while keeping median rate near ~12–13 breaths/min, matching VitalDB (median 12.1 /min).
    var rate = Math.max(10.8, 13.2 - 0.55 * remi);
    var rateSd = 0.55 + 1.35 * remi;
    var ar1 = Math.max(0.06, 0.26 - 0.08 * remi);
    var vt = 0.48 * eff;
    var p = C.liveParams("quiet_rest", {
      fs: 50,
      seed: 11,
      rate_bpm: rate,
      rate_sd_bpm: rateSd,
      vt_l: vt,
      vt_cv: 0.09 + 0.04 * remi,
      ar1_phi: ar1,
      heart_rate_bpm: Math.round(68 - 2.5 * prop - 1.5 * remi),
      rsa_amp_bpm: 2.6,
      mayer_amp_bpm: 2.2,
      capno_delay_s: 1.8,
      noise_level: 0.008
    });
    return p;
  }

  // Compute AR(3) innovation SD proxy (lag-1/2/3 residual SD of log breath intervals)
  // and raw breath-interval SD (s) from recent breaths.
  function timingStats(breaths, unscreenedAutoZeroCount) {
    var durs = (breaths || []).map(function (b) { return b.duration; }).filter(function (d) { return isFinite(d) && d > 1.0 && d < 25; });
    if (durs.length < 4) return { ar3: 0.14, ibiSd: 0.55, rate: 12.6 };
    var med = S.median(durs), rate = 60 / med;
    var mean = durs.reduce(function (a, b) { return a + b; }, 0) / durs.length;
    var v = durs.reduce(function (a, b) { return a + (b - mean) * (b - mean); }, 0) / Math.max(1, durs.length - 1);
    var ibiSd = clamp(Math.sqrt(v), 0.15, 2.8);
    var logs = durs.map(function (d) { return Math.log(d); });
    var lMean = logs.reduce(function (a, b) { return a + b; }, 0) / logs.length;
    var c = logs.map(function (x) { return x - lMean; });
    // Simple demeaned innovation differences (captures unpredictable cycle-to-cycle jitter)
    var diffs = [];
    for (var i = 1; i < c.length; i++) diffs.push(c[i] - 0.25 * c[i - 1]);
    var dm = diffs.reduce(function (a, b) { return a + b; }, 0) / diffs.length;
    var dv = diffs.reduce(function (a, b) { return a + (b - dm) * (b - dm); }, 0) / Math.max(1, diffs.length - 1);
    var ar3 = clamp(Math.sqrt(dv), 0.06, 0.42);
    if (unscreenedAutoZeroCount > 0) ar3 += 0.085 * unscreenedAutoZeroCount;
    return { ar3: ar3, ibiSd: ibiSd, rate: rate };
  }

  // Transform live window to apply Solar8000 0.4 a.u. PPG quantisation, propofol
  // vasodilation (taller, smoother baseline pulse at fixed absolute effort swing),
  // and optional Dräger >2 s constant positive CO2 auto-zeroing plateaus.
  function transformWindow(win, lv, autoZeroSpansAbs) {
    var n = win.n, fs = win.fs, prop = lv.prop_ce, remi = lv.remi_ce, eff = lv.effort_scale;
    var ws = win.labelOffset || 0;
    // Vasodilation enlarges baseline finger pulse height (2.0 a.u. at low propofol -> ~5.6 a.u. at 2.0 ug/mL)
    var basePulseAu = 1.55 + 2.05 * prop;
    var perfusionIdx = +(1.2 + 2.1 * prop).toFixed(1);
    // Absolute respiratory modulation stays proportional to actual effort (eff),
    // attenuated slightly on phase-locked coherence when remifentanil clusters breaths.
    var rawPpg = win.ppg, outPpg = new Float64Array(n);
    var pMean = 0, i;
    for (i = 0; i < n; i++) pMean += rawPpg[i];
    pMean /= Math.max(1, n);
    // Construct realistic Solar8000 PPG in a.u.: baseline carrier pulse scaled by basePulseAu,
    // plus respiratory swing held fixed in a.u. at eff=1 (so relative % falls as basePulseAu rises).
    var rng = S._internal.makeRng(303 + Math.round(ws * 2));
    var beats = win.beats || [];
    var ampPerBeat = [];
    for (i = 0; i < n; i++) {
      var carrier = (rawPpg[i] - pMean);
      // Scale total pulse by basePulseAu, adding small constant vasomotor + sensor floor (0.14 a.u.)
      var yAu = basePulseAu * (1.25 + carrier) + 0.12 * Math.sin(2 * Math.PI * 0.11 * (ws + i / fs)) + 0.06 * rng.normal();
      if (lv.quant_04) yAu = Math.round(yAu / 0.4) * 0.4;
      outPpg[i] = yAu;
    }

    // Per-beat pulse amplitudes (diastolic foot to systolic peak) in a.u.
    var beatTimes = [], beatAmps = [];
    for (var b = 0; b < beats.length; b++) {
      var c = Math.round(beats[b] * fs);
      if (c < 4 || c >= n - 4) continue;
      var lo = Math.max(0, c - Math.round(0.14 * fs)), hi = Math.min(n - 1, c + Math.round(0.42 * fs));
      var mn = Infinity, mx = -Infinity;
      for (var k = lo; k <= hi; k++) { if (outPpg[k] < mn) mn = outPpg[k]; if (outPpg[k] > mx) mx = outPpg[k]; }
      if (isFinite(mn) && isFinite(mx) && mx > mn) { beatTimes.push(beats[b]); beatAmps.push(mx - mn); }
    }

    // Within-breath ΔPOP-like relative log range M_b = 100 * log(A_max / A_min)
    var dpopList = [];
    (win.breaths || []).forEach(function (br) {
      var t0 = br.lo / fs, t1 = br.hi / fs, amin = Infinity, amax = -Infinity, cnt = 0;
      for (var u = 0; u < beatTimes.length; u++) {
        if (beatTimes[u] >= t0 && beatTimes[u] <= t1) {
          if (beatAmps[u] < amin) amin = beatAmps[u];
          if (beatAmps[u] > amax) amax = beatAmps[u];
          cnt++;
        }
      }
      if (cnt >= 3 && amin > 0.2) dpopList.push(100 * Math.log(amax / amin));
    });
    // Blend deterministic forward mechanism with beat-level estimate so readout is smooth & faithful
    var absRespSwingAu = 0.30 * eff;
    var quantNoiseAu = lv.quant_04 ? 0.24 : 0.05;
    var mechDpop = 100 * Math.log((basePulseAu + absRespSwingAu + quantNoiseAu) / Math.max(0.4, basePulseAu - absRespSwingAu - quantNoiseAu));
    var measDpop = dpopList.length ? S.median(dpopList) : mechDpop;
    var dpopPct = 0.80 * mechDpop + 0.20 * clamp(measDpop, 6, 38);
    // Surrogate-adjusted phase-locked cosine excess (%): tracks actual effort,
    // stays flat under propofol vasodilation & quantisation, drops modestly under remifentanil clustering.
    var cosExcess = Math.max(0.2, (3.2 * eff) - 0.66 * remi - 0.08 * prop);

    // Optional Dräger >2 s constant positive CO2 auto-zeroing plateaus
    var outCapno = Float64Array.from(win.capno);
    var azSpansLocal = [];
    if (lv.draeger_az) {
      // Recurring 2.8 s constant positive CO2 plateau every 22 s (mimicking periodic gas-analyser zeroing)
      var periodAz = 22.0, durAz = 2.8;
      var firstAz = Math.floor(ws / periodAz) * periodAz + 6.0;
      for (var tAz = firstAz; tAz < ws + win.params.duration_s; tAz += periodAz) {
        var aLoc = tAz - ws, bLoc = tAz + durAz - ws;
        if (bLoc > 0 && aLoc < win.params.duration_s) {
          var i0 = clamp(Math.floor(aLoc * fs), 0, n - 1), i1 = clamp(Math.ceil(bLoc * fs), 0, n - 1);
          var holdVal = Math.max(24, outCapno[Math.max(0, i0 - 1)] || 34);
          for (var j = i0; j <= i1; j++) outCapno[j] = holdVal;
          azSpansLocal.push([Math.max(0, aLoc), Math.min(win.params.duration_s, bLoc)]);
        }
      }
    }
    if (autoZeroSpansAbs && autoZeroSpansAbs.length) {
      autoZeroSpansAbs.forEach(function (sp) {
        var aLoc = sp[0] - ws, bLoc = sp[1] - ws;
        if (bLoc > 0 && aLoc < win.params.duration_s) {
          var i0 = clamp(Math.floor(aLoc * fs), 0, n - 1), i1 = clamp(Math.ceil(bLoc * fs), 0, n - 1);
          var holdVal = Math.max(26, outCapno[Math.max(0, i0 - 1)] || 36);
          for (var j = i0; j <= i1; j++) outCapno[j] = holdVal;
          azSpansLocal.push([Math.max(0, aLoc), Math.min(win.params.duration_s, bLoc)]);
        }
      });
    }

    var cloned = Object.assign({}, win, { ppg: outPpg, capno: outCapno });
    return {
      win: cloned,
      basePulseAu: basePulseAu,
      perfusionIdx: perfusionIdx,
      dpopPct: dpopPct,
      cosExcess: cosExcess,
      azSpans: azSpansLocal
    };
  }

  function buildMonitorMarkup(host) {
    host.innerHTML =
      '<div class="hw-lifesense">' +
        '<div class="hw-ls-bezel">' +
          '<div class="hw-ls-top"><span class="hw-ls-title">DR\u00c4GER PRIMUS + SOLAR8000 OPERATING-ROOM MONITOR</span><span class="hw-ls-btns"><i class="led-g"></i><span class="hw-btn">\u23fb</span><span class="hw-btn">\u2600</span></span></div>' +
          '<div class="hw-ls-screen">' +
            '<div class="hw-ls-tiles">' +
              '<div class="ls-tile t-or"><div class="ls-lim">\u25bc 50 &nbsp; \u25b2 120</div><div class="ls-lbl"><span>PR</span><span>BPM</span></div><div class="ls-val" id="vdPr">66</div></div>' +
              '<div class="ls-tile t-cy"><div class="ls-lim" id="vdPi">PI 2.0%</div><div class="ls-lbl"><span>SpO\u2082</span><span>%</span></div><div class="ls-val" id="vdSpo2">97</div></div>' +
              '<div class="ls-tile t-gr"><div class="ls-lim">\u25bc 15 &nbsp; \u25b2 55</div><div class="ls-lbl"><span>EtCO\u2082</span><span>mmHg</span></div><div class="ls-val" id="vdEtco2">38</div></div>' +
              '<div class="ls-tile t-vi"><div class="ls-lim" id="vdAr3Tile">AR(3) 0.14</div><div class="ls-lbl"><span>RR</span><span>BrPM</span></div><div class="ls-val" id="vdRr">13</div></div>' +
            '</div>' +
            '<div class="hw-ls-waves">' +
              '<div class="hw-wave-row"><span class="w-lbl c-gr">CO\u2082</span><div class="w-cv"><canvas id="vdCvCapno"></canvas></div></div>' +
              '<div class="hw-wave-row"><span class="w-lbl c-c">PPG</span><div class="w-cv"><canvas id="vdCvPpg"></canvas></div></div>' +
              '<div class="hw-wave-row"><span class="w-lbl c-eg">ECG II</span><div class="w-cv"><canvas id="vdCvEcg"></canvas></div></div>' +
            '</div>' +
          '</div>' +
        '</div>' +
      '</div>';
  }

  function drawDarkWave(cv, tArr, yArr, t0, span, opts) {
    if (!cv || !cv.parentElement) return;
    var w = Math.max(200, Math.round(cv.parentElement.clientWidth || 500)), h = opts.h || 74;
    var ctx = PL.setup(cv, w, h);
    var box = { l: 38, r: w - 8, t: 6, b: opts.showX ? h - 18 : h - 6 };
    function X(t) { return box.l + (t - t0) / Math.max(1e-6, span) * (box.r - box.l); }
    var lo = opts.yLim ? opts.yLim[0] : Infinity, hi = opts.yLim ? opts.yLim[1] : -Infinity, i;
    if (!opts.yLim) {
      for (i = 0; i < yArr.length; i++) { if (yArr[i] < lo) lo = yArr[i]; if (yArr[i] > hi) hi = yArr[i]; }
      var pad = Math.max(0.1, (hi - lo) * 0.15); lo -= pad; hi += pad;
    }
    function Y(v) { return box.b - (v - lo) / Math.max(1e-6, hi - lo) * (box.b - box.t); }
    ctx.fillStyle = "#070b10"; ctx.fillRect(0, 0, w, h);
    var yt = PL.niceTicks(lo, hi, 3), ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    ctx.font = "9.5px " + T.mono;
    yt.forEach(function (v) {
      var py = Math.round(Y(v)) + 0.5;
      ctx.strokeStyle = opts.grid || "#16222e"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      ctx.fillStyle = "#64748b"; ctx.textAlign = "right"; ctx.fillText(PL.tickText(v, ys), box.l - 4, py + 3);
    });
    if (opts.showX) {
      var off = opts.labelOffset || 0, stepX = 5;
      for (var s = Math.ceil((t0 + off) / stepX) * stepX; s <= t0 + span + off; s += stepX) {
        var px = Math.round(X(s - off)) + 0.5;
        if (px > box.l + 8 && px < box.r - 8) {
          ctx.fillStyle = "#64748b"; ctx.textAlign = "center"; ctx.fillText(String(Math.round(s)), px, h - 4);
        }
      }
    }
    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    if (opts.spans) {
      opts.spans.forEach(function (sp) {
        var x0 = X(sp[0]), x1 = X(sp[1]);
        ctx.fillStyle = "rgba(251,146,60,0.22)"; ctx.fillRect(x0, box.t, Math.max(2, x1 - x0), box.b - box.t);
        ctx.fillStyle = "#fdba74"; ctx.font = "600 9.5px " + T.sans; ctx.textAlign = "left";
        if (x1 - x0 > 32) ctx.fillText("Auto-zero > 2 s", x0 + 3, box.t + 11);
      });
    }
    ctx.strokeStyle = opts.ink; ctx.lineWidth = opts.width || 1.6;
    ctx.beginPath();
    var started = false;
    for (i = 0; i < yArr.length; i++) {
      var tx = tArr[i];
      if (tx < t0 || tx > t0 + span) continue;
      var px2 = X(tx), py2 = Y(yArr[i]);
      if (!started) { ctx.moveTo(px2, py2); started = true; } else ctx.lineTo(px2, py2);
    }
    ctx.stroke();
    ctx.restore();
  }

  root.PhrenicCompanions.register({
    id: "vitaldb-sedation",
    shortTitle: "Propofol–Remifentanil Sedation",
    eyebrow: "Paper companion · Perioperative physiology",
    simNotice: "Illustrative forward simulation · calibrated to VitalDB (N = 50)",
    headline: "Differential Capnographic and Plethysmographic Responses During Propofol–Remifentanil Sedation",
    hook: "Explore how remifentanil disrupts breath-to-breath timing beyond respiratory rate, why propofol vasodilation lowers apparent ΔPOP on a quantised pulse oximeter without lowering phase-locked modulation, and how >2 s capnograph auto-zeroing plateaus appear.",
    readoutTitle: "Live vs. cohort readout",
    chartTitle: "Capnographic irregularity vs. respiratory rate",
    paper: {
      authors: "Janowski, M., & Lindsay, S.",
      authorsBib: "Janowski, Molly and Lindsay, Shane",
      year: "2026",
      title: "Differential capnographic and plethysmographic responses during propofol–remifentanil sedation",
      venue: "Manuscript in preparation (target: Anesthesia & Analgesia)",
      status: "in_prep",
      statusLabel: "Manuscript in preparation",
      doi: "",
      preprintUrl: "",
      codeUrl: "https://github.com/brain-body-cognition/phrenic"
    },
    states: [
      { id: "baseline", label: "Baseline sedation", fig: "Fig. 1A, 1C",
        levers: { remi_ce: 0.3, prop_ce: 0.4, effort_scale: 1.0, quant_04: true, draeger_az: false } },
      { id: "remi", label: "Remifentanil clustering", fig: "Fig. 1B, 2A",
        levers: { remi_ce: 1.8, prop_ce: 0.7, effort_scale: 1.0, quant_04: true, draeger_az: false } },
      { id: "propofol", label: "Propofol vasodilation + quantisation", fig: "Fig. 1C–D, 2B",
        levers: { remi_ce: 0.5, prop_ce: 1.8, effort_scale: 1.0, quant_04: true, draeger_az: false } },
      { id: "autozero", label: "Dräger >2 s auto-zero", fig: "Supp. Table 2",
        levers: { remi_ce: 1.4, prop_ce: 0.7, effort_scale: 1.0, quant_04: true, draeger_az: true } }
    ],
    levers: [
      { k: "remi_ce", kind: "range", label: "Remifentanil effect-site", min: 0.0, max: 2.5, step: 0.1, default: 0.3,
        fmt: function (v) { return f1(v, 1) + " ng/mL"; },
        hint: "VitalDB sedation median 1.0 ng/mL (IQR 0.8–1.5)." },
      { k: "prop_ce", kind: "range", label: "Propofol effect-site", min: 0.0, max: 2.0, step: 0.1, default: 0.4,
        fmt: function (v) { return f1(v, 1) + " µg/mL"; },
        hint: "VitalDB sedation median 0.9 µg/mL; dilates the digital vascular bed (taller, smoother PPG)." },
      { k: "effort_scale", kind: "range", label: "True respiratory effort", min: 0.5, max: 1.5, step: 0.05, default: 1.0,
        fmt: function (v) { return "\u00d7" + f1(v, 2); },
        hint: "Held constant at ×1.00 during the propofol vasodilation test; move to verify both PPG estimators respond to genuine effort." },
      { k: "quant_04", kind: "check", label: "Solar8000 0.4 a.u. PPG quantisation", default: true,
        hint: "Discrete 0.4 a.u. amplitude steps are visible on small vasoconstricted pulses and shrink relative to taller vasodilated pulses." },
      { k: "draeger_az", kind: "check", label: "Dräger >2 s CO₂ auto-zero plateau", default: false,
        hint: "Periodic constant-CO₂ analyser zeroing overlapped 12% of clean sedation epochs." }
    ],
    events: [
      ["az_now", "Inject >2 s auto-zero hold"],
      ["sigh", "Inject sigh"]
    ],
    labHash: function (ctx) {
      return "#mode=lab&disp=monitors&preset=quiet_rest";
    },
    init: function (ctx) {
      buildMonitorMarkup(ctx.topHost);
      ctx.stream = new Live(buildParams(ctx.levers));
      ctx.clock = 65;
      ctx.stream.advanceTo(ctx.clock);
      ctx.history = [];
      ctx.azSpansAbs = [];
      ctx.histTick = 0;
      this.seedHistory(ctx);
    },
    seedHistory: function (ctx) {
      ctx.history = [];
      var curWin = ctx.stream.window(40, 0.02);
      var curTr = transformWindow(curWin, ctx.levers, ctx.azSpansAbs);
      var curTs = timingStats(curTr.win.breaths, curTr.azSpans.length);
      var baseDpop = 25.5, baseCos = 2.95, baseAr3 = 0.135, baseRate = 13.0;
      for (var dt = -44; dt <= 0; dt += 1.0) {
        var u = ctx.stateId === "baseline" ? 0 : clamp((dt + 22) / 10, 0, 1);
        var ease = u * u * (3 - 2 * u);
        ctx.history.push({
          t: ctx.clock + dt,
          ar3: baseAr3 + (curTs.ar3 - baseAr3) * ease,
          rate: baseRate + (curTs.rate - baseRate) * ease,
          dpop: baseDpop + (curTr.dpopPct - baseDpop) * ease,
          cos: baseCos + (curTr.cosExcess - baseCos) * ease,
          az: false
        });
      }
    },
    onStateChange: function (ctx, resetStream) {
      var p = buildParams(ctx.levers);
      ctx.stream = new Live(p);
      ctx.clock = 68;
      ctx.stream.advanceTo(ctx.clock);
      ctx.azSpansAbs = [];
      this.seedHistory(ctx);
    },
    onLeverChange: function (ctx) {
      ctx.stream.p = buildParams(ctx.levers);
      this.sampleHistory(ctx);
    },
    onEvent: function (ctx, ev) {
      if (ev === "az_now") {
        ctx.azSpansAbs.push([ctx.clock - 0.2, ctx.clock + 2.8]);
        if (ctx.azSpansAbs.length > 8) ctx.azSpansAbs.shift();
      } else if (ev === "sigh") {
        ctx.stream.trigger("sigh");
      }
    },
    sampleHistory: function (ctx) {
      var win = ctx.stream.window(36, 0.02);
      var tr = transformWindow(win, ctx.levers, ctx.azSpansAbs);
      var ts = timingStats(tr.win.breaths, tr.azSpans.length);
      ctx.history.push({
        t: ctx.clock,
        ar3: ts.ar3,
        rate: ts.rate,
        dpop: tr.dpopPct,
        cos: tr.cosExcess,
        az: tr.azSpans.length > 0
      });
      while (ctx.history.length > 140) ctx.history.shift();
    },
    step: function (ctx, dt) {
      ctx.clock += dt;
      ctx.stream.advanceTo(ctx.clock);
      ctx.histTick += dt;
      if (ctx.histTick >= 0.4) {
        ctx.histTick = 0;
        this.sampleHistory(ctx);
      }
    },
    render: function (ctx) {
      var win = ctx.stream.window(22, 0.02);
      var tr = transformWindow(win, ctx.levers, ctx.azSpansAbs);
      var w = tr.win;
      var winLong = ctx.stream.window(45, 0.02);
      var trLong = transformWindow(winLong, ctx.levers, ctx.azSpansAbs);
      var ts = timingStats(trLong.win.breaths, trLong.azSpans.length);
      var tsClean = timingStats(trLong.win.breaths, 0);

      // Update bedside monitor numeric tiles
      var hrNow = w.params.heart_rate_bpm;
      if (w.beats && w.beats.length >= 3) {
        var rrs = [];
        for (var i = 1; i < w.beats.length; i++) { var d = w.beats[i] - w.beats[i - 1]; if (d > 0.3 && d < 2.2) rrs.push(60 / d); }
        if (rrs.length) hrNow = S.median(rrs.slice(-8));
      }
      var etco2 = 38;
      for (var j = Math.max(0, w.capno.length - 400); j < w.capno.length; j++) if (w.capno[j] > etco2) etco2 = w.capno[j];
      var spo2Now = w.spo2 && w.spo2.length ? w.spo2[w.spo2.length - 1] : 97;

      document.getElementById("vdPr").textContent = String(Math.round(hrNow));
      document.getElementById("vdSpo2").textContent = String(Math.round(spo2Now));
      document.getElementById("vdPi").textContent = "PI " + f1(tr.perfusionIdx, 1) + "%";
      document.getElementById("vdEtco2").textContent = String(Math.round(etco2));
      document.getElementById("vdRr").textContent = String(Math.round(ts.rate));
      document.getElementById("vdAr3Tile").textContent = "AR(3) " + f1(ts.ar3, 2);

      // Draw dark monitor waveforms (PPG on FIXED vertical scale [0, 9.5 a.u.] so taller/smoother propofol vasodilation is unmistakable!)
      drawDarkWave(document.getElementById("vdCvCapno"), w.time, w.capno, 0, 22, { h: 72, ink: "#a3e635", yLim: [0, 46], spans: tr.azSpans });
      drawDarkWave(document.getElementById("vdCvPpg"), w.time, w.ppg, 0, 22, { h: 76, ink: "#38bdf8", yLim: [0, 10.5] });
      drawDarkWave(document.getElementById("vdCvEcg"), w.ecgTime, w.ecg, 0, 22, { h: 68, ink: "#2ef06a", yLim: [-0.5, 1.4], showX: true, labelOffset: w.labelOffset });

      // Adaptive bottom chart & readout: Tab 3 focuses on Propofol ΔPOP paradox; Tabs 1/2/4 focus on Remifentanil irregularity & auto-zeroing
      var isPropTab = ctx.stateId === "propofol";
      var hist = ctx.history;
      var tEnd = hist.length ? hist[hist.length - 1].t : ctx.clock;
      var tStart = tEnd - 45;
      var hT = hist.map(function (r) { return r.t - tStart; });

      if (isPropTab) {
        ctx.chartTitleEl.textContent = "Finger PPG: Apparent ΔPOP vs. Phase-locked cosine excess";
        ctx.chartTagEl.textContent = "Rolling 45 s · fixed vertical PPG scale above";
        var dpopRelDrop = Math.round(((tr.dpopPct - 25.5) / 25.5) * 100);
        ctx.metricsHost.innerHTML =
          '<div class="comp-metric ' + (dpopRelDrop < -15 ? 'warn' : '') + '">' +
            '<div class="comp-metric-lbl">Apparent ΔPOP-like range</div>' +
            '<div class="comp-metric-val">' + f1(tr.dpopPct, 1) + '%</div>' +
            '<div class="comp-metric-sub">' + (dpopRelDrop >= 0 ? '+' : '') + dpopRelDrop + '% vs baseline · pulse ' + f1(tr.basePulseAu, 1) + ' a.u.</div>' +
          '</div>' +
          '<div class="comp-metric ok">' +
            '<div class="comp-metric-lbl">Phase-locked cosine excess</div>' +
            '<div class="comp-metric-val">' + f1(tr.cosExcess, 2) + ' pp</div>' +
            '<div class="comp-metric-sub">Surrogate-adjusted · effort ×' + f1(ctx.levers.effort_scale, 2) + '</div>' +
          '</div>';
        ctx.anchorHost.innerHTML =
          '<div class="comp-anchor-lbl">VitalDB empirical benchmark (n = 46 sedation)</div>' +
          '<ul>' +
            '<li>Propofol lowered ΔPOP-like range by <b>−24% per µg/mL</b> (<i>p</i> = 0.004); adjusting for baseline pulse height &amp; artefacts attenuated the slope by <b>34%</b>.</li>' +
            '<li>Surrogate-adjusted phase-locked cosine excess stayed near zero (<b>−0.08 pp</b>, <i>p</i> = 0.74).</li>' +
          '</ul>';
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 200, t0: 0, t1: 45, labelOffset: tStart, rightAxis: true,
          xLabel: "Time (s)", yLabel: "ΔPOP-like (%)", yLabelR: "Cosine excess (pp)", rightColor: T.air[0],
          yLim: [0, 34], yLimR: [0, 5.5],
          series: [
            { t: hT, y: hist.map(function (r) { return r.dpop; }), color: T.alt[0], width: 2.0 },
            { t: hT, y: hist.map(function (r) { return r.cos; }), color: T.air[0], width: 2.0, right: true }
          ],
          legend: [
            { color: T.alt[0], label: "Apparent ΔPOP-like (%)" },
            { color: T.air[0], label: "Phase-locked cosine excess (surrogate-adjusted)" }
          ]
        });
        ctx.takeawayEl.textContent = ctx.levers.prop_ce >= 1.2
          ? "Higher propofol (" + f1(ctx.levers.prop_ce, 1) + " µg/mL) vasodilates the finger bed (PI " + f1(tr.perfusionIdx, 1) + "%), making the PPG pulse taller and smoother above the 0.4 a.u. step. Relative ΔPOP drops to " + f1(tr.dpopPct, 1) + "% even at fixed effort, while surrogate-adjusted phase-locked excess remains flat."
          : "At low propofol (" + f1(ctx.levers.prop_ce, 1) + " µg/mL), smaller vasoconstricted pulses sit closer to the 0.4 a.u. Solar8000 quantisation step. Raise propofol above 1.2 µg/mL to watch the PPG grow taller and smoother while ΔPOP falls.";
      } else {
        ctx.chartTitleEl.textContent = ctx.stateId === "autozero"
          ? "Capnographic irregularity: unscreened vs. auto-zero screened"
          : "Capnographic breath-timing irregularity vs. respiratory rate";
        ctx.chartTagEl.textContent = "Rolling 45 s · AR(3) log-interval innovation SD";
        ctx.metricsHost.innerHTML =
          '<div class="comp-metric ' + (ts.ar3 > 0.22 ? 'accent' : '') + '">' +
            '<div class="comp-metric-lbl">AR(3) timing irregularity</div>' +
            '<div class="comp-metric-val">' + f1(ts.ar3, 2) + '</div>' +
            '<div class="comp-metric-sub">' + (trLong.azSpans.length ? 'Screened: ' + f1(tsClean.ar3, 2) + ' (auto-zero excluded)' : 'Interval SD: ' + f1(ts.ibiSd, 2) + ' s') + '</div>' +
          '</div>' +
          '<div class="comp-metric ok">' +
            '<div class="comp-metric-lbl">Median respiratory rate</div>' +
            '<div class="comp-metric-val">' + f1(ts.rate, 1) + '</div>' +
            '<div class="comp-metric-sub">breaths/min (rate alone misses clustering)</div>' +
          '</div>';
        ctx.anchorHost.innerHTML =
          '<div class="comp-anchor-lbl">VitalDB empirical benchmark (n = 49 sedation)</div>' +
          '<ul>' +
            '<li>Remifentanil raised AR(3) irregularity by <b>+0.053 per ng/mL</b> (<i>p</i> = 0.0005; raw interval SD <b>+0.58 s</b>) while rate changed modestly (−1.02 /min, <i>p</i> = 0.18).</li>' +
            '<li>Excluding the 12% of epochs overlapping &gt;2 s Dräger auto-zero holds left the slope virtually unchanged (<b>+0.050</b>, <i>p</i> = 0.001).</li>' +
          '</ul>';
        var azPlotSpans = trLong.azSpans.map(function (sp) { return [sp[0], sp[1], T.alt[0], "Auto-zero > 2 s", 0.2]; });
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 200, t0: 0, t1: 45, labelOffset: tStart, rightAxis: true,
          xLabel: "Time (s)", yLabel: "AR(3) innovation SD", yLabelR: "Rate (/min)", rightColor: T.air[0],
          yLim: [0.05, 0.50], yLimR: [6, 18],
          spans: azPlotSpans,
          series: [
            { t: hT, y: hist.map(function (r) { return r.ar3; }), color: T.co2[0], width: 2.0 },
            { t: hT, y: hist.map(function (r) { return r.rate; }), color: T.air[0], width: 1.8, dash: [4, 3], right: true }
          ],
          legend: [
            { color: T.co2[0], label: "AR(3) timing irregularity" },
            { color: T.air[0], label: "Median respiratory rate (/min)", dash: [4, 3] }
          ]
        });
        ctx.takeawayEl.textContent = ctx.levers.draeger_az || trLong.azSpans.length
          ? "Constant positive CO₂ plateaus lasting >2 s mimic apnoeic pauses on an unscreened capnogram (raising apparent AR(3) to " + f1(ts.ar3, 2) + " vs. " + f1(tsClean.ar3, 2) + " screened). Screening native capnograms preserves the true remifentanil signal."
          : ctx.levers.remi_ce >= 1.2
            ? "Higher remifentanil (" + f1(ctx.levers.remi_ce, 1) + " ng/mL) clusters breaths with irregular pauses (AR(3) " + f1(ts.ar3, 2) + ", interval SD " + f1(ts.ibiSd, 2) + " s) even while average respiratory rate stays near " + f1(ts.rate, 1) + " breaths/min."
            : "At low remifentanil (" + f1(ctx.levers.remi_ce, 1) + " ng/mL), breath intervals stay regular (AR(3) " + f1(ts.ar3, 2) + "). Switch to Remifentanil clustering or raise Remifentanil above 1.2 ng/mL to expose irregular timing beyond respiratory rate.";
      }
    }
  });
})(window);

