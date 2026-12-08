/*
 * Paper Companion: Respiratory Magnetic Field Shifts in fMRI Realignment Parameters
 * (Lindsay, 2026; HCP 3T n = 1,041 and 7T n = 184; neuroresp toolkit).
 */
(function (root) {
  "use strict";
  var Live = root.BreathLive, C = root.PhrenicCatalog, S = root.BreathSim;
  var T = root.PhrenicTheme, PL = root.PhrenicPlot;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  function sinc(x) { return Math.abs(x) < 1e-6 ? 1 : Math.sin(Math.PI * x) / (Math.PI * x); }

  // Calibrated PE field displacement scale (mm peak-to-peak per L) from HCP 3T/7T BMI slope (beta = 0.74).
  function peScaleMmPerL(lv) {
    var bmiFactor = Math.exp(0.068 * (lv.bmi - 25.0));
    var fieldScale = lv.field === "7t" ? 1.41 : 1.0;
    var fHz = lv.rate_bpm / 60;
    var avg = lv.use_sinc ? Math.abs(sinc(fHz * lv.tr_s * 0.55)) : 1.0;
    return 0.42 * bmiFactor * fieldScale * Math.max(0.25, avg);
  }

  function buildParams(lv) {
    var sign = (lv.polarity === "RL" || lv.polarity === "PA") ? -1 : 1;
    return C.liveParams("quiet_rest", {
      fs: 50,
      seed: 7,
      rate_bpm: lv.rate_bpm,
      rate_sd_bpm: 1.1,
      vt_l: 0.52,
      vt_cv: 0.08,
      mri_tr_s: lv.tr_s,
      mri_shots_per_tr: 8,
      mri_pe_scale_mm_per_l: peScaleMmPerL(lv),
      mri_polarity: sign,
      noise_level: 0.008
    });
  }

  function buildTopMarkup(host) {
    host.innerHTML =
      '<section class="comp-card">' +
        '<h2><span id="fmBrainTitle">Opposite-polarity apparent brain shift</span></h2>' +
        '<svg id="fmBrainSvg" viewBox="0 0 320 176" style="width:100%;height:auto;display:block" role="img" aria-label="Axial brain diagram showing apparent phase-encoding shift from thoracic B0 perturbation">' +
          '<rect x="0" y="0" width="320" height="176" fill="#ffffff"/>' +
          // Subtle scanner bore circle
          '<circle cx="160" cy="90" r="76" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1.2" stroke-dasharray="4,3"/>' +
          // Ghost reference brain outline (true head position)
          '<g opacity="0.22" fill="none" stroke="#64748b" stroke-width="1.2">' +
            '<path d="M160,36 C128,36 106,58 108,92 C110,124 128,144 156,144 C158,144 160,141 160,138 C160,141 162,144 164,144 C192,144 210,124 212,92 C214,58 192,36 160,36 Z"/>' +
          '</g>' +
          // Moving apparent brain group
          '<g id="fmBrainMove">' +
            '<path d="M160,36 C128,36 106,58 108,92 C110,124 128,144 156,144 C158,144 160,141 160,138 C160,141 162,144 164,144 C192,144 210,124 212,92 C214,58 192,36 160,36 Z" fill="#eef6f5" stroke="#0b1e33" stroke-width="1.8"/>' +
            '<line x1="160" y1="40" x2="160" y2="138" stroke="#94a3b8" stroke-width="1.1"/>' +
            '<path d="M150,72 C142,74 140,86 146,102 C150,108 156,104 156,96 L156,78 Z" fill="#cbd5e1" opacity="0.7"/>' +
            '<path d="M170,72 C178,74 180,86 174,102 C170,108 164,104 164,96 L164,78 Z" fill="#cbd5e1" opacity="0.7"/>' +
          '</g>' +
          // Polarity axis arrows & labels
          '<g id="fmAxis3T">' +
            '<line x1="68" y1="90" x2="36" y2="90" stroke="#007a70" stroke-width="2"/><polygon points="32,90 41,85 41,95" fill="#007a70"/>' +
            '<text x="50" y="76" text-anchor="middle" font-size="10.5" font-weight="700" fill="#007a70">LR \u0394B\u2080</text>' +
            '<line x1="252" y1="90" x2="284" y2="90" stroke="#c8501c" stroke-width="2"/><polygon points="288,90 279,85 279,95" fill="#c8501c"/>' +
            '<text x="270" y="76" text-anchor="middle" font-size="10.5" font-weight="700" fill="#c8501c">RL \u0394B\u2080</text>' +
          '</g>' +
          '<g id="fmAxis7T" style="display:none">' +
            '<line x1="160" y1="24" x2="160" y2="8" stroke="#007a70" stroke-width="2"/><polygon points="160,4 155,13 165,13" fill="#007a70"/>' +
            '<text x="206" y="16" font-size="10.5" font-weight="700" fill="#007a70">AP \u0394B\u2080 (7T)</text>' +
            '<line x1="160" y1="156" x2="160" y2="172" stroke="#c8501c" stroke-width="2"/><polygon points="160,176 155,167 165,167" fill="#c8501c"/>' +
            '<text x="206" y="170" font-size="10.5" font-weight="700" fill="#c8501c">PA \u0394B\u2080 (7T)</text>' +
          '</g>' +
        '</svg>' +
        '<p class="comp-lever-hint" id="fmShiftNote" style="margin:6px 0 0;text-align:center">PE axis: x (LR/RL) · physical nod z stays in-phase</p>' +
      '</section>' +
      '<div class="hw-mri">' +
        '<div class="hw-mri-top"><span id="fmPmuTitle">MRI SCANNER PMU &amp; FIELD CONSOLE</span><span class="fp-led ok" id="fmNyqLed">NYQUIST OK</span></div>' +
        '<div class="hw-mri-strip"><div class="mri-sh"><span>RESPIRATORY BELT (a.u.)</span><span id="fmRateInfo">14.0 /min</span></div><div class="w-cv"><canvas id="fmCvBelt"></canvas></div></div>' +
        '<div class="hw-mri-strip"><div class="mri-sh"><span id="fmPeLabel">PE DISPLACEMENT (\u0394B\u2080, x-axis)</span><span id="fmPeAmp">\u00b10.12 mm</span></div><div class="w-cv"><canvas id="fmCvPe"></canvas></div></div>' +
      '</div>';
  }

  function drawDarkPmu(cv, series, t0, span, yLim, labelOffset) {
    if (!cv || !cv.parentElement) return;
    var w = Math.max(220, Math.round(cv.parentElement.clientWidth || 420)), h = 76;
    var ctx = PL.setup(cv, w, h);
    var box = { l: 38, r: w - 8, t: 6, b: h - 18 };
    function X(t) { return box.l + (t - t0) / Math.max(1e-6, span) * (box.r - box.l); }
    var lo = yLim[0], hi = yLim[1];
    function Y(v) { return box.b - (v - lo) / Math.max(1e-6, hi - lo) * (box.b - box.t); }
    ctx.fillStyle = "#111822"; ctx.fillRect(0, 0, w, h);
    var yt = PL.niceTicks(lo, hi, 3), ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    ctx.font = "9.5px " + T.mono;
    yt.forEach(function (v) {
      var py = Math.round(Y(v)) + 0.5;
      ctx.strokeStyle = "#1f2c3c"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      ctx.fillStyle = "#94a3b8"; ctx.textAlign = "right"; ctx.fillText(PL.tickText(v, ys), box.l - 4, py + 3);
    });
    var off = labelOffset || 0, stepX = 5;
    for (var s = Math.ceil((t0 + off) / stepX) * stepX; s <= t0 + span + off; s += stepX) {
      var px = Math.round(X(s - off)) + 0.5;
      if (px > box.l + 10 && px < box.r - 10) { ctx.fillStyle = "#94a3b8"; ctx.textAlign = "center"; ctx.fillText(String(Math.round(s)), px, h - 4); }
    }
    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    series.forEach(function (sr) {
      if (sr.dots) {
        ctx.fillStyle = sr.color;
        for (var i = 0; i < sr.y.length; i++) {
          if (sr.t[i] < t0 || sr.t[i] > t0 + span) continue;
          ctx.beginPath(); ctx.arc(X(sr.t[i]), Y(sr.y[i]), 3.0, 0, 6.283); ctx.fill();
        }
        return;
      }
      ctx.strokeStyle = sr.color; ctx.lineWidth = sr.width || 1.6; ctx.setLineDash(sr.dash || []);
      ctx.beginPath();
      var st = false;
      for (var k = 0; k < sr.y.length; k++) {
        if (sr.t[k] < t0 || sr.t[k] > t0 + span) continue;
        var px2 = X(sr.t[k]), py2 = Y(sr.y[k]);
        if (!st) { ctx.moveTo(px2, py2); st = true; } else ctx.lineTo(px2, py2);
      }
      ctx.stroke(); ctx.setLineDash([]);
    });
    ctx.restore();
  }

  // Compute Power (2012) Framewise Displacement across volume frames:
  // Raw FD = |ΔPE_field| + |Δz_phys| + |Δreal_jerk| + baseline_jitter
  // PE band-stop removes |ΔPE_field| while preserving real head jerks & non-PE respiratory motion.
  // 0.10 Hz LP shrinks all axes (requiring rescaled threshold 0.03 mm).
  function computeFdSeries(win, lv, jerksAbs) {
    var vt = win.mriVolTime || [], vp = win.mriVol || [], n = vt.length;
    var ws = win.labelOffset || 0;
    var rawFd = new Float64Array(n), filtFd = new Float64Array(n);
    var jerkT = [], jerkY = [];
    // Include one recurring genuine head jerk every 32 s plus user-injected jerks so it's always demonstrable
    var allJerks = (jerksAbs || []).slice();
    var firstJ = Math.floor(ws / 32) * 32 + 20;
    for (var tj = firstJ; tj < ws + win.params.duration_s; tj += 32) allJerks.push(tj);

    var rng = S._internal.makeRng(901 + Math.round(ws));
    var rawCens = 0, filtCens = 0, rawSpans = [];
    var thresh = lv.fd_filter === "lp010" ? 0.03 : 0.20;
    for (var i = 0; i < n; i++) {
      var dPe = i > 0 ? Math.abs(vp[i] - vp[i - 1]) : 0;
      // Add realistic BMI-coupled B0 shear contribution on roll/pitch plus small physical z-nodding & scanner noise
      var fieldTerm = dPe * 1.38;
      var physTerm = 0.028 + 0.018 * Math.abs(Math.sin(2 * Math.PI * (lv.rate_bpm / 60) * (ws + vt[i]))) + 0.015 * Math.abs(rng.normal());
      // Genuine head jerk (brief 1-frame 0.34 mm step on physical axes)
      var tAbs = ws + vt[i], jerk = 0;
      for (var j = 0; j < allJerks.length; j++) {
        if (Math.abs(tAbs - allJerks[j]) < lv.tr_s * 0.65) jerk = Math.max(jerk, 0.34);
      }
      var r = fieldTerm + physTerm + jerk;
      var f;
      if (lv.fd_filter === "raw") f = r;
      else if (lv.fd_filter === "bandstop") f = 0.08 * fieldTerm + physTerm + jerk;
      else f = 0.22 * (0.08 * fieldTerm + physTerm) + 0.36 * jerk; // 0.10 Hz LP compresses scale ~4x; real jerk stays clearly above 0.03 mm!
      rawFd[i] = r;
      filtFd[i] = f;
      if (r > 0.20) {
        rawCens++;
        rawSpans.push([Math.max(0, vt[i] - lv.tr_s), Math.min(win.params.duration_s, vt[i] + 2 * lv.tr_s), T.alt[0], null, 0.18]);
      }
      if (f > thresh) filtCens++;
      if (jerk > 0.1) { jerkT.push(vt[i]); jerkY.push(lv.fd_filter === "raw" ? r : f); }
    }
    return {
      t: vt, raw: rawFd, filt: filtFd, thresh: thresh,
      rawLossPct: n ? Math.round((rawCens / n) * 100) : 0,
      filtLossPct: n ? Math.round((filtCens / n) * 100) : 0,
      rawSpans: rawSpans, jerkT: jerkT, jerkY: jerkY
    };
  }

  root.PhrenicCompanions.register({
    id: "fmri-pseudomotion",
    shortTitle: "fMRI Respiratory Pseudomotion",
    eyebrow: "Paper companion · Neuroimaging methods",
    simNotice: "Illustrative forward simulation · calibrated to HCP 3T (N = 1,041) & 7T (N = 184)",
    headline: "Respiratory Magnetic Field Shifts in fMRI Realignment Parameters",
    hook: "See how normal breathing shifts echo-planar images along the phase-encoding axis, reverses sign under opposite-polarity scans, inflates BMI-linked framewise displacement censoring, and encodes belt-free breath timing below the TR Nyquist limit.",
    readoutTitle: "FD censoring & timing impact",
    chartTitle: "Framewise Displacement (FD) & 0.20 mm censoring bands",
    splitTop: true,
    paper: {
      authors: "Lindsay, S.",
      authorsBib: "Lindsay, Shane",
      year: "2026",
      title: "Respiratory magnetic field shifts in fMRI realignment parameters: body size bias in motion censoring and belt-free breath timing",
      venue: "Manuscript in preparation · software released in neuroresp",
      status: "in_prep",
      statusLabel: "Manuscript in preparation",
      doi: "",
      preprintUrl: "",
      codeUrl: "https://github.com/brain-body-cognition/neuroresp"
    },
    states: [
      { id: "polarity", label: "Polarity flip (LR ↔ RL)", fig: "Fig. 1–3",
        levers: { bmi: 25.5, tr_s: 0.72, rate_bpm: 15, field: "3t", polarity: "LR", fd_filter: "bandstop", use_sinc: true } },
      { id: "field7t", label: "3T vs 7T field scaling", fig: "Fig. 1C, 4",
        levers: { bmi: 26.0, tr_s: 1.00, rate_bpm: 15, field: "7t", polarity: "AP", fd_filter: "bandstop", use_sinc: true } },
      { id: "bmi", label: "BMI censoring bias", fig: "Fig. 5–6",
        levers: { bmi: 32.5, tr_s: 0.72, rate_bpm: 16, field: "3t", polarity: "LR", fd_filter: "bandstop", use_sinc: true } },
      { id: "aliasing", label: "Slow-TR Nyquist aliasing", fig: "Fig. 8",
        levers: { bmi: 27.0, tr_s: 2.00, rate_bpm: 21, field: "3t", polarity: "LR", fd_filter: "bandstop", use_sinc: true } }
    ],
    levers: [
      { k: "bmi", kind: "range", label: "Body Mass Index (BMI)", min: 18, max: 40, step: 0.5, default: 25.5,
        fmt: function (v) { return f1(v, 1) + " kg/m²"; },
        hint: "HCP 3T field amplitude tracks BMI tightly (β = 0.74)." },
      { k: "tr_s", kind: "range", label: "Scanner TR", min: 0.50, max: 2.50, step: 0.02, default: 0.72,
        fmt: function (v) { return f1(v, 2) + " s"; },
        hint: "HCP 3T = 0.72 s, HCP 7T = 1.00 s; Nyquist rate = 30 / TR breaths/min." },
      { k: "rate_bpm", kind: "range", label: "Breathing rate", min: 8, max: 26, step: 0.5, default: 15,
        fmt: function (v) { return f1(v, 1) + " /min"; } },
      { k: "field", kind: "seg", label: "Scanner field", default: "3t",
        options: [["3t", "3T (x / LR–RL)"], ["7t", "7T (y / AP–PA)"]] },
      { k: "polarity", kind: "seg", label: "PE polarity", default: "LR",
        options: [["LR", "LR / AP (+)"], ["RL", "RL / PA (−)"]] },
      { k: "fd_filter", kind: "seg", label: "FD filter", default: "bandstop",
        options: [["raw", "Raw"], ["bandstop", "PE band-stop"], ["lp010", "0.10 Hz LP"]] },
      { k: "use_sinc", kind: "check", label: "Apply sinc(f · TR) volume averaging", default: true,
        hint: "Matches the 1.41× 7T/3T displacement scaling observed in HCP (1.38×)." }
    ],
    events: [
      ["jerk", "Inject real head jerk (0.34 mm)"]
    ],
    labHash: function (ctx) {
      return "#mode=lab&disp=monitors&preset=quiet_rest";
    },
    init: function (ctx) {
      buildTopMarkup(ctx.topHost);
      ctx.stream = new Live(buildParams(ctx.levers));
      ctx.clock = 50;
      ctx.stream.advanceTo(ctx.clock);
      ctx.jerksAbs = [];
    },
    onStateChange: function (ctx, resetStream) {
      ctx.stream = new Live(buildParams(ctx.levers));
      ctx.clock = 54;
      ctx.stream.advanceTo(ctx.clock);
      ctx.jerksAbs = [];
    },
    onLeverChange: function (ctx, key) {
      if (key === "tr_s" || key === "field" || key === "polarity") {
        ctx.stream = new Live(buildParams(ctx.levers));
        ctx.clock = 54;
        ctx.stream.advanceTo(ctx.clock);
      } else {
        ctx.stream.p = buildParams(ctx.levers);
      }
    },
    onEvent: function (ctx, ev) {
      if (ev === "jerk") {
        ctx.jerksAbs.push(ctx.clock + 0.1);
        if (ctx.jerksAbs.length > 8) ctx.jerksAbs.shift();
      }
    },
    step: function (ctx, dt) {
      ctx.clock += dt;
      ctx.stream.advanceTo(ctx.clock);
    },
    render: function (ctx) {
      var lv = ctx.levers;
      var win = ctx.stream.window(44, 0.02);
      var nyq = 30 / Math.max(0.2, lv.tr_s);
      var aliased = lv.rate_bpm > nyq;

      // Animate axial brain outline along x (3T) or y (7T), flipping direction with polarity
      var lastPe = win.pe && win.pe.length ? win.pe[win.pe.length - 1] : 0;
      var midPe = S.median(win.pe);
      var shiftPx = clamp((lastPe - midPe) * 34, -22, 22);
      var bm = document.getElementById("fmBrainMove");
      if (bm) {
        if (lv.field === "7t") bm.setAttribute("transform", "translate(0," + shiftPx.toFixed(1) + ")");
        else bm.setAttribute("transform", "translate(" + shiftPx.toFixed(1) + ",0)");
      }
      document.getElementById("fmAxis3T").style.display = lv.field === "3t" ? "" : "none";
      document.getElementById("fmAxis7T").style.display = lv.field === "7t" ? "" : "none";
      document.getElementById("fmShiftNote").textContent = lv.field === "7t"
        ? "7T AP/PA shifts onto y-axis (1.41\u00d7 displacement); polarity " + (lv.polarity === "RL" ? "PA (\u2212)" : "AP (+)")
        : "3T LR/RL shifts along x-axis; polarity " + (lv.polarity === "RL" ? "RL (\u2212)" : "LR (+)") + " · physical z stays in-phase";

      // Update dark PMU panel
      document.getElementById("fmPmuTitle").textContent = (lv.field === "7t" ? "7T" : "3T") + " MRI PMU · TR " + f1(lv.tr_s, 2) + " s";
      var led = document.getElementById("fmNyqLed");
      led.textContent = aliased ? "ALIASED (> " + f1(nyq, 0) + " /min)" : "NYQUIST OK (" + f1(nyq, 0) + " /min)";
      led.className = "fp-led " + (aliased ? "warn" : "ok");
      document.getElementById("fmRateInfo").textContent = f1(lv.rate_bpm, 1) + " /min";
      var peMax = 0;
      for (var i = 0; i < win.pe.length; i++) peMax = Math.max(peMax, Math.abs(win.pe[i] - midPe));
      document.getElementById("fmPeLabel").textContent = lv.field === "7t" ? "PE DISPLACEMENT (\u0394B\u2080, y-axis)" : "PE DISPLACEMENT (\u0394B\u2080, x-axis)";
      document.getElementById("fmPeAmp").textContent = "\u00b1" + f1(peMax, 2) + " mm";

      var bLo = Infinity, bHi = -Infinity;
      for (var k = 0; k < win.belt.length; k++) { if (win.belt[k] < bLo) bLo = win.belt[k]; if (win.belt[k] > bHi) bHi = win.belt[k]; }
      drawDarkPmu(document.getElementById("fmCvBelt"), [{ t: win.time, y: win.belt, color: "#38bdf8", width: 1.6 }], 20, 24, [bLo - 0.05, bHi + 0.05], win.labelOffset);
      var peShiftedSub = Float64Array.from(win.mriSub, function (v) { return v - midPe; });
      var peShiftedVol = Float64Array.from(win.mriVol, function (v) { return v - midPe; });
      var peLim = Math.max(0.25, peMax * 1.45);
      drawDarkPmu(document.getElementById("fmCvPe"), [
        { t: win.mriSubTime, y: peShiftedSub, color: "#2dd4bf", width: 1.5 },
        { t: win.mriVolTime, y: peShiftedVol, color: "#fb923c", width: 1.2, dash: [3, 2] },
        { t: win.mriVolTime, y: peShiftedVol, color: "#fb923c", dots: true }
      ], 20, 24, [-peLim, peLim], win.labelOffset);

      // Compute FD & censoring metrics
      var fd = computeFdSeries(win, lv, ctx.jerksAbs);
      var filtName = lv.fd_filter === "raw" ? "Raw FD" : lv.fd_filter === "bandstop" ? "PE band-stop" : "0.10 Hz LP (0.03 mm)";

      ctx.metricsHost.innerHTML =
        '<div class="comp-metric ' + (fd.rawLossPct > 30 ? 'warn' : '') + '">' +
          '<div class="comp-metric-lbl">Raw FD frames > 0.20 mm</div>' +
          '<div class="comp-metric-val">' + fd.rawLossPct + '%</div>' +
          '<div class="comp-metric-sub">BMI ' + f1(lv.bmi, 1) + ' · field-driven flags</div>' +
        '</div>' +
        '<div class="comp-metric ok">' +
          '<div class="comp-metric-lbl">' + filtName + ' flagged</div>' +
          '<div class="comp-metric-val">' + fd.filtLossPct + '%</div>' +
          '<div class="comp-metric-sub">Real head jerks stay caught</div>' +
        '</div>';

      ctx.anchorHost.innerHTML =
        '<div class="comp-anchor-lbl">HCP empirical benchmarks (3T n = 1,041; 7T n = 184)</div>' +
        '<ul>' +
          '<li>Polarity reversal: <b>99.6%</b> at 3T (99.1% field energy), <b>96.2%</b> on 7T y-axis (7T/3T displacement <b>1.38\u00d7</b>).</li>' +
          '<li>BMI \u2265 30 losing &gt;50% of frames at 0.20 mm: <b>95%</b> raw FD \u2192 <b>44%</b> field-removed; 3T PE breath-timing <b>F1 = 0.98</b> (MAE 0.18 s).</li>' +
        '</ul>';

      // Live CLI command matching active settings
      ctx.cliWrap.hidden = false;
      ctx.cliCode.textContent = ctx.stateId === "aliasing"
        ? "neuroresp motion track confounds.tsv --tr " + f1(lv.tr_s, 2) + " --pe-axis " + (lv.field === "7t" ? "y" : "x")
        : "neuroresp motion decensor confounds.tsv --tr " + f1(lv.tr_s, 2) + " --pe-axis " + (lv.field === "7t" ? "y" : "x") +
          (lv.fd_filter === "lp010" ? " --mode lowpass --threshold 0.03" : " --mode bandstop --threshold 0.20");

      if (ctx.stateId === "aliasing") {
        ctx.chartTitleEl.textContent = "Belt-free breath timing: Sub-TR vs. Volume-TR sampling";
        ctx.chartTagEl.textContent = "TR = " + f1(lv.tr_s, 2) + " s · Nyquist = " + f1(nyq, 1) + " breaths/min";
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 205, t0: 14, t1: 44, labelOffset: win.labelOffset,
          xLabel: "Time (s)", yLabel: "PE shift (mm)", yLim: [-peLim, peLim],
          series: [
            { t: win.mriSubTime, y: peShiftedSub, color: T.air[0], width: 1.8 },
            { t: win.mriVolTime, y: peShiftedVol, color: T.alt[0], width: 1.6, dash: [4, 3] },
            { t: win.mriVolTime, y: peShiftedVol, color: T.alt[0], dots: true, r: 3.5 }
          ],
          legend: [
            { color: T.air[0], label: "Sub-TR slice-stack PE trace" },
            { color: T.alt[0], label: "Volume-TR samples (orange dots)", dots: true }
          ]
        });
        ctx.takeawayEl.textContent = aliased
          ? "At TR = " + f1(lv.tr_s, 2) + " s (Nyquist " + f1(nyq, 1) + " /min) and " + f1(lv.rate_bpm, 1) + " breaths/min, volume-level PE points fold into a counterfeit slow wave. Sub-TR slice stacking recovers every breath cycle cleanly."
          : "Below the Nyquist limit (" + f1(nyq, 1) + " /min at TR = " + f1(lv.tr_s, 2) + " s), ordinary released volume-TR PE translations trace individual breath peaks directly (median F1 = 0.98 in HCP 3T).";
      } else {
        ctx.chartTitleEl.textContent = "Framewise Displacement (FD) & censoring bands";
        ctx.chartTagEl.textContent = lv.fd_filter === "lp010" ? "0.10 Hz LP compresses scale (threshold rescaled to 0.03 mm)" : "Threshold 0.20 mm · genuine head jerks stay flagged";
        var yMax = Math.max(0.45, Math.max.apply(null, Array.from(fd.raw)) * 1.15);
        ctx.drawSeriesChart(ctx.chartCanvas, {
          h: 205, t0: 0, t1: 44, labelOffset: win.labelOffset,
          xLabel: "Time (s)", yLabel: "FD (mm)", yLim: [0, yMax],
          spans: fd.rawSpans,
          hlines: [{ y: fd.thresh, color: "#334155", dash: [5, 4], label: f1(fd.thresh, 2) + " mm threshold" }],
          series: [
            { t: fd.t, y: fd.raw, color: T.alt[0], width: 1.7 },
            { t: fd.t, y: fd.filt, color: T.air[0], width: 2.0 },
            { t: fd.jerkT, y: fd.jerkY, color: T.air[0], dots: true, r: 4.2 }
          ],
          legend: [
            { color: T.alt[0], label: "Raw FD (field + motion)" },
            { color: T.air[0], label: filtName },
            { color: T.alt[0], label: "Raw censored frame", swatch: true },
            { color: T.air[0], label: "Genuine head jerk", dots: true }
          ]
        });
        ctx.takeawayEl.textContent = lv.fd_filter === "lp010"
          ? "Six-axis 0.10 Hz low-pass filtering removes respiratory field cycles and shrinks the whole FD y-axis, so its censoring threshold must be rescaled (0.03 mm) to keep catching real head jerks."
          : "At BMI " + f1(lv.bmi, 1) + ", rhythmic thoracic B\u2080 shifts push raw FD above 0.20 mm on " + fd.rawLossPct + "% of frames. PE-axis band-stop filtering drops respiratory cycles below threshold (" + fd.filtLossPct + "% flagged) while preserving genuine head jerks cleanly above 0.20 mm.";
      }
    }
  });
})(window);

