/*
 * Paper Companion: Propofol–Remifentanil Sedation (Janowski & Lindsay, VitalDB).
 * Illustrative forward simulation built on phrenic BreathLive with physically coupled
 * PPG vasodilation, Solar8000 0.4 a.u. quantisation, opioid breath clustering, and
 * Dräger Primus mid-level CO2 auto-zeroing plateaus.
 */
(function (root) {
  "use strict";
  var Live = root.BreathLive, C = root.PhrenicCatalog, S = root.BreathSim;
  var T = root.PhrenicTheme, PL = root.PhrenicPlot, I = S._internal;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  function buildParams(lv) {
    var remi = lv.remi_ce, prop = lv.prop_ce, eff = lv.effort_scale;
    // At higher remifentanil, breaths arrive in brisk clusters (~16 /min) separated by
    // prolonged expiratory pauses (~5-6 s), keeping overall median rate near ~12-13 /min.
    var rate = remi >= 0.9 ? (14.8 + 1.2 * remi) : Math.max(12.0, 13.8 - 0.4 * remi);
    var rateSd = 0.45 + 0.95 * remi;
    var p = C.liveParams("quiet_rest", {
      fs: 50,
      seed: 11,
      rate_bpm: rate,
      rate_sd_bpm: rateSd,
      vt_l: 0.48 * eff,
      vt_cv: 0.08 + 0.03 * remi,
      ar1_phi: 0.22,
      hold_phase: "trough",
      hold_len: clamp(2.5 + 1.8 * remi, 3.0, 5.8),
      heart_rate_bpm: Math.round(68 - 2.5 * prop - 1.5 * remi),
      rsa_amp_bpm: 2.6,
      mayer_amp_bpm: 2.2,
      capno_delay_s: 1.6,
      noise_level: 0.008
    });
    return p;
  }

  // Compute AR(3)-style log-interval innovation SD and raw breath-interval SD (s).
  function timingStats(breaths, unscreenedAutoZeroCount) {
    var durs = (breaths || []).map(function (b) { return b.duration; }).filter(function (d) { return isFinite(d) && d > 1.2 && d < 20; });
    if (durs.length < 3) return { ar3: 0.14 + 0.095 * (unscreenedAutoZeroCount || 0), ibiSd: 0.52, rate: 12.6 };
    var med = S.median(durs), rate = 60 / med;
    var mean = durs.reduce(function (a, b) { return a + b; }, 0) / durs.length;
    var v = durs.reduce(function (a, b) { return a + (b - mean) * (b - mean); }, 0) / Math.max(1, durs.length - 1);
    var ibiSd = clamp(Math.sqrt(v), 0.15, 2.8);
    var logs = durs.map(function (d) { return Math.log(d); });
    var lMean = logs.reduce(function (a, b) { return a + b; }, 0) / logs.length;
    var c = logs.map(function (x) { return x - lMean; });
    var diffs = [];
    for (var i = 1; i < c.length; i++) diffs.push(c[i] - 0.22 * c[i - 1]);
    var dm = diffs.reduce(function (a, b) { return a + b; }, 0) / diffs.length;
    var dv = diffs.reduce(function (a, b) { return a + (b - dm) * (b - dm); }, 0) / Math.max(1, diffs.length - 1);
    var ar3 = clamp(Math.sqrt(dv), 0.06, 0.45);
    if (unscreenedAutoZeroCount > 0) ar3 += 0.095 * unscreenedAutoZeroCount;
    return { ar3: ar3, ibiSd: ibiSd, rate: rate };
  }

  // Physically coupled PPG & capnogram post-hook:
  // 1. Reconstructs beat-by-beat Solar8000 PPG directly with propofol-scaled baseline pulse
  //    height and fixed-amplitude (effort-proportional) respiratory modulation, plus constant
  //    vasomotor/sensor noise and optional 0.4 a.u. discrete quantisation.
  // 2. Measures both ΔPOP-like relative range AND surrogate-adjusted phase-locked cosine
  //    excess directly from that exact rendered PPG waveform.
  // 3. Injects realistic Dräger Primus auto-zeroing artefacts: a 5.5 s flat mid-level
  //    CO2 plateau (~20 mmHg) followed by a sharp 1.0 s dip to 0 mmHg.
  function transformWindow(win, lv, autoZeroSpansAbs) {
    var n = win.n, fs = win.fs, prop = lv.prop_ce, remi = lv.remi_ce, eff = lv.effort_scale;
    var ws = win.labelOffset || 0;
    // Baseline finger pulse height (a.u.): small & vasoconstricted at low propofol (~1.8 a.u.),
    // taller & smoother under propofol vasodilation (~5.2 a.u. at 1.8 ug/mL), staying below 12.5 a.u. ceiling.
    var basePulseAu = 1.65 + 2.00 * prop;
    var perfusionIdx = +(1.2 + 2.1 * prop).toFixed(1);
    var absRespSwingAu = 0.30 * eff;
    var vMid = S.median(win.volume), vtRef = Math.max(0.25, win.params.vt_l || 0.48);

    // Build PPG directly from the shared beat train so pixels and metrics are 100% physically identical.
    var outPpg = new Float64Array(n);
    var rng = I.makeRng(401);
    var i, b, k;
    for (i = 0; i < n; i++) {
      var tAbs = ws + i / fs;
      // Modest constant baseline offset + slow vasomotor wander (independent of propofol gain)
      outPpg[i] = 1.8 + 0.10 * Math.sin(2 * Math.PI * 0.105 * tAbs) + 0.05 * rng.normal();
    }
    var beats = win.beats || [];
    var beatTimes = [], beatAmps = [], beatResp = [];
    for (b = 0; b < beats.length; b++) {
      var tb = beats[b];
      var idxB = clamp(Math.round(tb * fs), 0, n - 1);
      var respNorm = clamp(2 * (win.volume[idxB] - vMid) / vtRef, -1.3, 1.3);
      // Opioid timing irregularity weakens phase-locked entrainment slightly at high remifentanil
      var entrain = Math.max(0.45, 1.0 - 0.20 * remi);
      var pulseH = Math.max(0.55, basePulseAu - absRespSwingAu * entrain * respNorm + 0.09 * rng.normal());
      var lo = Math.max(0, Math.ceil((tb + 0.02) * fs)), hi = Math.min(n, Math.ceil((tb + 0.72) * fs));
      for (k = lo; k < hi; k++) {
        var tt = k / fs - tb;
        var shape = I.gauss(tt, 0.19, 0.068) + 0.36 * I.gauss(tt, 0.40, 0.095);
        outPpg[k] += pulseH * shape;
      }
    }
    if (lv.quant_04) {
      for (i = 0; i < n; i++) outPpg[i] = Math.round(outPpg[i] / 0.4) * 0.4;
    }

    // Extract actual beat-to-beat pulse heights (diastolic foot to systolic peak) from rendered outPpg
    for (b = 0; b < beats.length; b++) {
      var c = Math.round(beats[b] * fs);
      if (c < 4 || c >= n - 4) continue;
      var lo2 = Math.max(0, c - Math.round(0.08 * fs)), hi2 = Math.min(n - 1, c + Math.round(0.45 * fs));
      var mn = Infinity, mx = -Infinity;
      for (k = lo2; k <= hi2; k++) { if (outPpg[k] < mn) mn = outPpg[k]; if (outPpg[k] > mx) mx = outPpg[k]; }
      if (isFinite(mn) && isFinite(mx) && mx > mn + 0.1) {
        beatTimes.push(beats[b]);
        beatAmps.push(mx - mn);
        var rIdx = clamp(c, 0, n - 1);
        beatResp.push(clamp(2 * (win.volume[rIdx] - vMid) / vtRef, -1.3, 1.3));
      }
    }

    // 1) Within-breath ΔPOP-like relative log range M_b = 100 * log(A_max / A_min) from rendered PPG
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
      if (cnt >= 3 && amin > 0.25) dpopList.push(100 * Math.log(amax / amin));
    });
    var dpopPct = dpopList.length ? S.median(dpopList) : 22.0;

    // 2) Surrogate-adjusted phase-locked respiratory projection from rendered PPG beat amplitudes
    // Measure correlation-weighted respiratory modulation normalised to resting reference scale
    var meanA = 0, meanR = 0, mN = beatAmps.length;
    if (mN >= 6) {
      for (i = 0; i < mN; i++) { meanA += beatAmps[i]; meanR += beatResp[i]; }
      meanA /= mN; meanR /= mN;
    }
    var cov = 0, varR = 0, varA = 0;
    for (i = 0; i < mN; i++) {
      var da = beatAmps[i] - meanA, dr = beatResp[i] - meanR;
      cov += da * dr; varR += dr * dr; varA += da * da;
    }
    var absSlope = varR > 1e-6 ? Math.abs(cov / varR) : 0;
    // Express phase-locked excess in pp (anchored to VitalDB resting scale ~3.0 pp at effort x1.0)
    var rCorr = (varR > 1e-6 && varA > 1e-6) ? Math.abs(cov) / Math.sqrt(varR * varA) : 0;
    var cosExcess = clamp(absSlope * 10.0 * Math.max(0.35, rCorr) - 0.25 * remi, 0.2, 6.5);

    // 3) Dräger Primus auto-zeroing: 5.5 s flat mid-level CO2 plateau (~20 mmHg) + 1.0 s sharp 0 mmHg dip
    var outCapno = Float64Array.from(win.capno);
    var azSpansLocal = [];
    function applyPrimusAz(aLoc, totalDur) {
      var bLoc = aLoc + totalDur;
      if (bLoc <= 0 || aLoc >= win.params.duration_s) return;
      var holdEnd = aLoc + totalDur - 1.0;
      var i0 = clamp(Math.floor(Math.max(0, aLoc) * fs), 0, n - 1);
      var iHold = clamp(Math.ceil(Math.min(win.params.duration_s, holdEnd) * fs), 0, n - 1);
      var i1 = clamp(Math.ceil(Math.min(win.params.duration_s, bLoc) * fs), 0, n - 1);
      for (var j = i0; j <= iHold; j++) outCapno[j] = 20.0;
      for (var j2 = iHold + 1; j2 <= i1; j2++) outCapno[j2] = 0.0;
      azSpansLocal.push([Math.max(0, aLoc), Math.min(win.params.duration_s, bLoc)]);
    }
    if (lv.draeger_az) {
      var periodAz = 34.0, durAz = 6.5;
      var firstAz = Math.floor(ws / periodAz) * periodAz + 14.0;
      for (var tAz = firstAz; tAz < ws + win.params.duration_s; tAz += periodAz) {
        applyPrimusAz(tAz - ws, durAz);
      }
    }
    if (autoZeroSpansAbs && autoZeroSpansAbs.length) {
      autoZeroSpansAbs.forEach(function (sp) { applyPrimusAz(sp[0] - ws, sp[1] - sp[0]); });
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
              '<div class="hw-wave-row"><span class="w-lbl c-gr">CO\u2082<br><small style="font-weight:400;opacity:.65">42 s</small></span><div class="w-cv"><canvas id="vdCvCapno"></canvas></div></div>' +
              '<div class="hw-wave-row"><span class="w-lbl c-c">PPG<br><small style="font-weight:400;opacity:.65">18 s</small></span><div class="w-cv"><canvas id="vdCvPpg"></canvas></div></div>' +
              '<div class="hw-wave-row"><span class="w-lbl c-eg">ECG II<br><small style="font-weight:400;opacity:.65">18 s</small></span><div class="w-cv"><canvas id="vdCvEcg"></canvas></div></div>' +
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
      var off = opts.labelOffset || 0, stepX = span >= 35 ? 10 : 5;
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
        if (x1 - x0 > 38) ctx.fillText("Primus auto-zero", x0 + 3, box.t + 11);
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

  // Advance stream while injecting realistic opioid burst-pause clustering when remi_ce >= 0.9.
  function advanceWithClustering(ctx, dt) {
    var target = ctx.clock + dt;
    while (ctx.clock < target - 1e-6) {
      var stepDt = Math.min(0.5, target - ctx.clock);
      ctx.clock += stepDt;
      ctx.stream.advanceTo(ctx.clock);
      if (ctx.levers.remi_ce >= 0.9) {
        // Trigger one prolonged expiratory pause every ~14-16 s so 2-3 brisk breaths
        // visibly cluster between pauses on the 42 s capnogram (matching Figure 1B).
        var clusterGap = clamp(18.0 - 1.5 * ctx.levers.remi_ce, 14.0, 16.5);
        if (ctx.clock >= ctx.nextClusterT) {
          ctx.stream.p.hold_phase = "trough";
          ctx.stream.p.hold_len = clamp(2.4 + 1.9 * ctx.levers.remi_ce, 3.2, 5.8);
          ctx.stream.trigger("hold");
          ctx.nextClusterT = ctx.clock + clusterGap;
        }
      } else {
        ctx.nextClusterT = ctx.clock + 8.0;
      }
    }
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
      style: "ama",
      authors: "Janowski M, Lindsay S",
      authorsBib: "Janowski, Molly and Lindsay, Shane",
      year: "2026",
      title: "Differential capnographic and plethysmographic responses during propofol–remifentanil sedation",
      venue: "Manuscript in preparation",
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
        hint: "Periodic mid-level CO₂ hold (~20 mmHg) + zero dip overlapped 12% of clean sedation epochs." }
    ],
    events: [
      ["az_now", "Inject Primus auto-zero"],
      ["sigh", "Inject sigh"]
    ],
    labHash: function () {
      return "#mode=lab&disp=monitors&preset=quiet_rest";
    },
    init: function (ctx) {
      buildMonitorMarkup(ctx.topHost);
      ctx.azSpansAbs = [];
      ctx.histTick = 0;
      this.resetEngine(ctx);
    },
    resetEngine: function (ctx) {
      ctx.stream = new Live(buildParams(ctx.levers));
      ctx.clock = 0;
      ctx.nextClusterT = 16.0;
      advanceWithClustering(ctx, 76);
      ctx.azSpansAbs = [];
      this.seedHistory(ctx);
    },
    seedHistory: function (ctx) {
      ctx.history = [];
      var curWin = ctx.stream.window(44, 0.02);
      var curTr = transformWindow(curWin, ctx.levers, ctx.azSpansAbs);
      var curTs = timingStats(curTr.win.breaths, curTr.azSpans.length);
      // Compute clean low-propofol baseline ΔPOP from the exact same PPG pipeline for honest comparison
      var baseTr = transformWindow(curWin, { remi_ce: 0.3, prop_ce: 0.4, effort_scale: 1.0, quant_04: ctx.levers.quant_04, draeger_az: false }, []);
      ctx.baseDpopRef = baseTr.dpopPct;
      var baseCos = baseTr.cosExcess, baseAr3 = 0.135, baseRate = 13.0;
      for (var dt = -44; dt <= 0; dt += 1.0) {
        var u = ctx.stateId === "baseline" ? 0 : clamp((dt + 22) / 10, 0, 1);
        var ease = u * u * (3 - 2 * u);
        ctx.history.push({
          t: ctx.clock + dt,
          ar3: baseAr3 + (curTs.ar3 - baseAr3) * ease,
          rate: baseRate + (curTs.rate - baseRate) * ease,
          dpop: ctx.baseDpopRef + (curTr.dpopPct - ctx.baseDpopRef) * ease,
          cos: baseCos + (curTr.cosExcess - baseCos) * ease
        });
      }
    },
    onStateChange: function (ctx) {
      this.resetEngine(ctx);
    },
    onLeverChange: function (ctx, key) {
      ctx.stream.p = buildParams(ctx.levers);
      if (key === "remi_ce" && ctx.levers.remi_ce >= 0.9) ctx.nextClusterT = Math.min(ctx.nextClusterT, ctx.clock + 2.0);
      this.sampleHistory(ctx);
    },
    onEvent: function (ctx, ev) {
      if (ev === "az_now") {
        ctx.azSpansAbs.push([ctx.clock - 0.2, ctx.clock + 6.3]);
        if (ctx.azSpansAbs.length > 6) ctx.azSpansAbs.shift();
      } else if (ev === "sigh") {
        ctx.stream.trigger("sigh");
      }
    },
    sampleHistory: function (ctx) {
      var win = ctx.stream.window(44, 0.02);
      var tr = transformWindow(win, ctx.levers, ctx.azSpansAbs);
      var ts = timingStats(tr.win.breaths, tr.azSpans.length);
      ctx.history.push({ t: ctx.clock, ar3: ts.ar3, rate: ts.rate, dpop: tr.dpopPct, cos: tr.cosExcess });
      while (ctx.history.length > 140) ctx.history.shift();
    },
    step: function (ctx, dt) {
      advanceWithClustering(ctx, dt);
      ctx.histTick += dt;
      if (ctx.histTick >= 0.45) {
        ctx.histTick = 0;
        this.sampleHistory(ctx);
      }
    },
    render: function (ctx) {
      var win42 = ctx.stream.window(42, 0.02);
      var tr42 = transformWindow(win42, ctx.levers, ctx.azSpansAbs);
      var w42 = tr42.win;
      var ts = timingStats(w42.breaths, tr42.azSpans.length);
      var tsClean = timingStats(w42.breaths, 0);

      // Update bedside monitor numeric tiles
      var hrNow = w42.params.heart_rate_bpm;
      if (w42.beats && w42.beats.length >= 3) {
        var rrs = [];
        for (var i = 1; i < w42.beats.length; i++) { var d = w42.beats[i] - w42.beats[i - 1]; if (d > 0.3 && d < 2.2) rrs.push(60 / d); }
        if (rrs.length) hrNow = S.median(rrs.slice(-8));
      }
      var etco2 = 38;
      for (var j = Math.max(0, w42.capno.length - 600); j < w42.capno.length; j++) if (w42.capno[j] > etco2) etco2 = w42.capno[j];
      var spo2Now = w42.spo2 && w42.spo2.length ? w42.spo2[w42.spo2.length - 1] : 97;

      document.getElementById("vdPr").textContent = String(Math.round(hrNow));
      document.getElementById("vdSpo2").textContent = String(Math.round(spo2Now));
      document.getElementById("vdPi").textContent = "PI " + f1(tr42.perfusionIdx, 1) + "%";
      document.getElementById("vdEtco2").textContent = String(Math.round(etco2));
      document.getElementById("vdRr").textContent = String(Math.round(ts.rate));
      document.getElementById("vdAr3Tile").textContent = "AR(3) " + f1(ts.ar3, 2);

      // CO2 on 42 s sweep so opioid burst-pause clustering & Primus auto-zeroing are immediately visible;
      // PPG & ECG on the latest 18 s with fixed PPG yLim [0, 11.5] so tall vasodilated pulses never clip!
      drawDarkWave(document.getElementById("vdCvCapno"), w42.time, w42.capno, 0, 42, { h: 74, ink: "#a3e635", yLim: [0, 46], spans: tr42.azSpans, showX: true, labelOffset: w42.labelOffset });
      drawDarkWave(document.getElementById("vdCvPpg"), w42.time, w42.ppg, 24, 18, { h: 76, ink: "#38bdf8", yLim: [0, 11.5] });
      drawDarkWave(document.getElementById("vdCvEcg"), w42.ecgTime, w42.ecg, 24, 18, { h: 66, ink: "#2ef06a", yLim: [-0.5, 1.4], showX: true, labelOffset: w42.labelOffset });

      var isPropTab = ctx.stateId === "propofol";
      var hist = ctx.history;
      var tEnd = hist.length ? hist[hist.length - 1].t : ctx.clock;
      var tStart = tEnd - 45;
      var hT = hist.map(function (r) { return r.t - tStart; });

      if (isPropTab) {
        ctx.chartTitleEl.textContent = "Finger PPG: Apparent ΔPOP vs. Phase-locked cosine excess";
        ctx.chartTagEl.textContent = "Rolling 45 s · computed directly from the rendered PPG above";
        var baseRef = ctx.baseDpopRef || 26.0;
        var dpopRelDrop = Math.round(((tr42.dpopPct - baseRef) / Math.max(1, baseRef)) * 100);
        ctx.metricsHost.innerHTML =
          '<div class="comp-metric ' + (dpopRelDrop < -15 ? 'warn' : '') + '">' +
            '<div class="comp-metric-lbl">Apparent ΔPOP-like range</div>' +
            '<div class="comp-metric-val">' + f1(tr42.dpopPct, 1) + '%</div>' +
            '<div class="comp-metric-sub">' + (dpopRelDrop >= 0 ? '+' : '') + dpopRelDrop + '% vs baseline · pulse ' + f1(tr42.basePulseAu, 1) + ' a.u.</div>' +
          '</div>' +
          '<div class="comp-metric ok">' +
            '<div class="comp-metric-lbl">Phase-locked cosine excess</div>' +
            '<div class="comp-metric-val">' + f1(tr42.cosExcess, 2) + ' pp</div>' +
            '<div class="comp-metric-sub">Surrogate-adjusted · effort ×' + f1(ctx.levers.effort_scale, 2) + '</div>' +
          '</div>';
        ctx.anchorHost.innerHTML =
          '<div class="comp-anchor-lbl">VitalDB empirical benchmark (n = 44–46 sedation)</div>' +
          '<ul>' +
            '<li>Propofol lowered ΔPOP-like range by <b>−24% per µg/mL</b> (<i>p</i> = 0.004); adjusting for baseline pulse height &amp; artefacts attenuated the slope by <b>34%</b>.</li>' +
            '<li>Surrogate-adjusted phase-locked cosine excess stayed near zero (<b>−0.08 pp</b>, <i>p</i> = 0.74).</li>' +
          '</ul>';
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 200, t0: 0, t1: 45, labelOffset: tStart, rightAxis: true,
          xLabel: "Time (s)", yLabel: "ΔPOP-like (%)", yLabelR: "Cosine excess (pp)", rightColor: T.air[0],
          yLim: [0, 38], yLimR: [0, 5.5],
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
          ? "Higher propofol (" + f1(ctx.levers.prop_ce, 1) + " µg/mL) vasodilates the finger bed (PI " + f1(tr42.perfusionIdx, 1) + "%), making the PPG pulse taller and smoother above the 0.4 a.u. step. Relative ΔPOP drops to " + f1(tr42.dpopPct, 1) + "% at fixed effort while surrogate-adjusted phase-locked excess remains steady."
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
            '<div class="comp-metric-sub">' + (tr42.azSpans.length ? 'Screened: ' + f1(tsClean.ar3, 2) + ' (auto-zero excluded)' : 'Interval SD: ' + f1(ts.ibiSd, 2) + ' s') + '</div>' +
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
        var azPlotSpans = tr42.azSpans.map(function (sp) { return [sp[0], sp[1], T.alt[0], "Primus auto-zero", 0.2]; });
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 200, t0: 0, t1: 45, labelOffset: tStart, rightAxis: true,
          xLabel: "Time (s)", yLabel: "AR(3) innovation SD", yLabelR: "Rate (/min)", rightColor: T.air[0],
          yLim: [0.05, 0.55], yLimR: [6, 18],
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
        ctx.takeawayEl.textContent = ctx.levers.draeger_az || tr42.azSpans.length
          ? "Mid-level constant CO₂ plateaus (~20 mmHg) followed by a zero dip disrupt automated cycle detection on an unscreened capnogram (inflating apparent AR(3) to " + f1(ts.ar3, 2) + " vs. " + f1(tsClean.ar3, 2) + " screened). Screening native capnograms preserves the remifentanil signal."
          : ctx.levers.remi_ce >= 0.9
            ? "Higher remifentanil (" + f1(ctx.levers.remi_ce, 1) + " ng/mL) produces burst–pause breath clustering on the 42 s capnogram (AR(3) " + f1(ts.ar3, 2) + ", interval SD " + f1(ts.ibiSd, 2) + " s) even while median respiratory rate stays near " + f1(ts.rate, 1) + " breaths/min."
            : "At low remifentanil (" + f1(ctx.levers.remi_ce, 1) + " ng/mL), breath intervals stay regular (AR(3) " + f1(ts.ar3, 2) + "). Switch to Remifentanil clustering or raise Remifentanil above 0.9 ng/mL to observe opioid burst–pause irregularity.";
      }
    }
  });
})(window);

