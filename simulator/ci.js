/*
 * Live Bayesian credible & prior predictive intervals (50% and 90% nested fans).
 * Uses a deterministic 28-draw common-random-number ensemble calibrated to phrenic's
 * sensor physics and lifespan/hardware priors (src/phrenic/priors.py & replay.py),
 * indexed smoothly in absolute time so scrolling live ribbons never flicker.
 */
(function (root) {
  "use strict";
  var S = root.BreathSim;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }

  // Precompute 28 common-random-number draws once so bands scroll smoothly.
  var N_DRAWS = 28;
  var DRAWS = (function () {
    var rng = S && S._internal ? S._internal.makeRng(2026) : null;
    function norm() {
      if (rng) return rng.normal();
      return 0;
    }
    function unif() {
      if (rng) return rng.uniform();
      return 0.5;
    }
    var out = [];
    for (var d = 0; d < N_DRAWS; d++) {
      out.push({
        zScale: norm(),
        zOff: norm(),
        zLag: norm(),
        zDrift: norm(),
        zClip: norm(),
        zHold: norm(),
        zNoise: norm(),
        ph1: unif() * 6.2831853,
        f1: 0.14 + unif() * 0.24,
        ph2: unif() * 6.2831853,
        f2: 0.04 + unif() * 0.08
      });
    }
    return out;
  })();

  function spanVal(arr) {
    var lo = Infinity, hi = -Infinity;
    for (var i = 0; i < arr.length; i++) {
      var v = arr[i];
      if (isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; }
    }
    if (!isFinite(lo)) return 1;
    return Math.max(1e-4, hi - lo);
  }

  function inAnyWindow(t, wins) {
    if (!wins || !wins.length) return -1;
    for (var i = 0; i < wins.length; i++) {
      if (t >= wins[i][0] && t <= wins[i][1]) return t - wins[i][0];
    }
    return -1;
  }

  function quantilesFromSamples(col) {
    col.sort();
    // 28 draws -> indices 1 (5%), 7 (25%), 13/14 (50%), 20 (75%), 26 (95%)
    return [col[1], col[7], 0.5 * (col[13] + col[14]), col[20], col[26]];
  }

  // ------------------------------------------------------------------
  // 1. Posterior credible interval on hidden physiology (Explore)
  //    targetKey: 'flow' | 'volume' | 'effort'
  //    observedKeys: array of active recorded sensor keys
  // ------------------------------------------------------------------
  function posteriorBand(targetKey, sim, observedKeys) {
    var arr = targetKey === "flow" ? sim.flow : targetKey === "effort" ? sim.pmus : sim.volume;
    if (!arr || !sim.time || !sim.n) return null;
    var has = {}; (observedKeys || []).forEach(function (k) { has[k] = true; });
    var p = sim.params || {}, fs = sim.fs || 100, n = sim.n;
    var stride = Math.max(1, Math.floor(n / 220));
    var m = Math.ceil(n / stride);
    var tOut = new Float64Array(m), lo90 = new Float64Array(m), lo50 = new Float64Array(m);
    var med = new Float64Array(m), hi50 = new Float64Array(m), hi90 = new Float64Array(m);
    var amp = Math.max(targetKey === "effort" ? 3.5 : 0.25, spanVal(arr));
    var offT = sim.labelOffset || 0;

    // Structural observability from recorded montage + physiological regime
    var scaleSd = 0.24, lagSd = 0.14, addSd = 0.08;
    var rsaWeak = clamp((5.5 - (p.rsa_amp_bpm || 6)) / 4.5, 0, 1);
    var obstructed = (p.resistance_cmh2o_s_l || 4) > 6 || (p.ventilation_heterogeneity || 0) > 0.2;
    if (has.flow) {
      if (targetKey === "volume") { scaleSd = 0.07; lagSd = 0.04; addSd = 0.03; }
      else if (targetKey === "effort") { scaleSd = obstructed ? 0.26 : 0.19; lagSd = 0.10; addSd = obstructed ? 0.10 : 0.06; }
      else { scaleSd = 0.04; lagSd = 0.02; addSd = 0.02; }
    } else if (has.bands || has.bandsum) {
      scaleSd = targetKey === "effort" ? 0.27 : 0.13;
      lagSd = targetKey === "flow" ? 0.10 : 0.07;
      addSd = targetKey === "effort" ? 0.10 : 0.05;
    } else if (has.belt || has.mri) {
      var aliased = has.mri && !has.belt && (p.rate_bpm || 14) > 30 / Math.max(0.4, p.mri_tr_s || 1.5);
      scaleSd = aliased ? 0.34 : 0.16;
      lagSd = aliased ? 0.28 : 0.11;
      addSd = aliased ? 0.18 : 0.06;
    } else if (has.capno || has.imped) {
      scaleSd = 0.21; lagSd = 0.15; addSd = 0.09;
    } else if (has.ecg || has.ppg) {
      // Wearables: observability degrades markedly as RSA declines with ageing (priors.py)
      scaleSd = 0.26 + 0.18 * rsaWeak;
      lagSd = 0.18 + 0.16 * rsaWeak;
      addSd = 0.12 + 0.12 * rsaWeak;
    }

    var nonNeg = targetKey === "volume" || targetKey === "effort";
    var col = new Float64Array(N_DRAWS), hpTau = 1 / Math.max(0.01, 2 * Math.PI * (p.ac_highpass_hz || 0.05));
    for (var j = 0; j < m; j++) {
      var i = Math.min(n - 1, j * stride), t = sim.time[i], tAbs = offT + t;
      tOut[j] = t;
      var isClipped = !!(has.belt && sim.clipped && sim.clipped[i]);
      var looseDt = has.belt ? inAnyWindow(t, sim.looseWindows) : -1;
      var holdDt = inAnyWindow(t, sim.holdWindows);
      var occDt = inAnyWindow(t, sim.obstructiveWindows);
      // Dynamic event-driven uncertainty expansion
      var extra = 0;
      if (isClipped) extra += 0.22 * amp;
      if (looseDt >= 0) extra += 0.30 * amp;
      if (holdDt >= 0 && has.belt && !has.flow) extra += 0.22 * amp * (1 - Math.exp(-holdDt / Math.max(1.5, hpTau)));
      if (occDt >= 0 && targetKey === "effort") extra += 0.24 * amp;

      for (var d = 0; d < N_DRAWS; d++) {
        var dr = DRAWS[d];
        var src = clamp(i + Math.round(dr.zLag * lagSd * fs), 0, n - 1);
        var sc = Math.exp(dr.zScale * scaleSd);
        var drift = addSd * amp * (0.65 * Math.sin(6.2831853 * dr.f1 * tAbs + dr.ph1) + 0.35 * Math.sin(6.2831853 * dr.f2 * tAbs + dr.ph2));
        var evPert = extra * (0.6 * dr.zClip + 0.4 * Math.sin(6.2831853 * dr.f1 * tAbs + dr.ph2));
        var val = arr[src] * sc + dr.zOff * 0.04 * amp + drift + evPert;
        if (nonNeg) val = Math.max(0, val);
        col[d] = val;
      }
      var q = quantilesFromSamples(col);
      lo90[j] = q[0]; lo50[j] = q[1]; med[j] = q[2]; hi50[j] = q[3]; hi90[j] = q[4];
    }
    return { t: tOut, lo90: lo90, lo50: lo50, med: med, hi50: hi50, hi90: hi90 };
  }

  // ------------------------------------------------------------------
  // 2. Forward prior predictive band per sensor (Lab Standard view)
  //    Reflects population & hardware priors from phrenic/priors.py.
  // ------------------------------------------------------------------
  var SENSOR_PRIORS = {
    flow:     { scale: 0.05, lag: 0.02, add: 0.02, nonNeg: false },
    volume:   { scale: 0.06, lag: 0.02, add: 0.02, nonNeg: true },
    pressure: { scale: 0.18, lag: 0.04, add: 0.04, nonNeg: false },
    therm:    { scale: 0.16, lag: 0.18, add: 0.05, nonNeg: false },
    bands:    { scale: 0.14, lag: 0.06, add: 0.03, nonNeg: true },
    bandsum:  { scale: 0.12, lag: 0.05, add: 0.03, nonNeg: true },
    belt:     { scale: 0.22, lag: 0.08, add: 0.05, nonNeg: false },
    capno:    { scale: 0.08, lag: 0.22, add: 0.03, nonNeg: true },
    imped:    { scale: 0.24, lag: 0.08, add: 0.05, nonNeg: false },
    effort:   { scale: 0.20, lag: 0.05, add: 0.04, nonNeg: true },
    mri:      { scale: 0.30, lag: 0.06, add: 0.04, nonNeg: false },
    bold:     { scale: 0.32, lag: 0.35, add: 0.08, nonNeg: false },
    ppg:      { scale: 0.24, lag: 0.05, add: 0.07, nonNeg: false },
    ecg:      { scale: 0.14, lag: 0.01, add: 0.03, nonNeg: false },
    megAp:    { scale: 0.26, lag: 0.05, add: 0.06, nonNeg: false },
    megPitch: { scale: 0.28, lag: 0.05, add: 0.06, nonNeg: false }
  };

  function predictiveBand(sensorKey, sim, mainSeries) {
    var sr = mainSeries && mainSeries[0];
    if (!sr || !sr.t || !sr.y || sr.y.length < 3) return null;
    var sp = SENSOR_PRIORS[sensorKey] || { scale: 0.15, lag: 0.05, add: 0.04, nonNeg: false };
    var tIn = sr.t, yIn = sr.y, n = yIn.length;
    var dtEst = n > 1 ? Math.max(1e-4, (tIn[n - 1] - tIn[0]) / (n - 1)) : 0.01;
    var fsEff = 1 / dtEst;
    var stride = Math.max(1, Math.floor(n / 200));
    var m = Math.ceil(n / stride);
    var tOut = new Float64Array(m), lo90 = new Float64Array(m), lo50 = new Float64Array(m);
    var hi50 = new Float64Array(m), hi90 = new Float64Array(m);
    var amp = spanVal(yIn), offT = sim.labelOffset || 0;
    var rail = sensorKey === "belt" && sim.rail !== null && sim.rail !== undefined ? sim.rail : null;
    var col = new Float64Array(N_DRAWS);

    for (var j = 0; j < m; j++) {
      var i = Math.min(n - 1, j * stride), t = tIn[i], tAbs = offT + t;
      tOut[j] = t;
      var clipBoost = (sensorKey === "belt" && sim.clipped && sim.clipped[Math.min(sim.n - 1, Math.round(t * (sim.fs || 100)))]) ? 0.14 * amp : 0;
      for (var d = 0; d < N_DRAWS; d++) {
        var dr = DRAWS[d];
        var src = clamp(i + Math.round(dr.zLag * sp.lag * fsEff), 0, n - 1);
        var sc = Math.exp(dr.zScale * sp.scale);
        var drift = sp.add * amp * Math.sin(6.2831853 * dr.f1 * tAbs + dr.ph1);
        var val = yIn[src] * sc + drift + clipBoost * dr.zClip;
        if (sp.nonNeg) val = Math.max(0, val);
        if (rail !== null && val > rail) val = rail;
        col[d] = val;
      }
      var q = quantilesFromSamples(col);
      lo90[j] = q[0]; lo50[j] = q[1]; hi50[j] = q[3]; hi90[j] = q[4];
    }
    return { t: tOut, lo90: lo90, lo50: lo50, hi50: hi50, hi90: hi90 };
  }

  // Shared canvas helper to paint nested 90% + 50% ribbons cleanly behind a curve.
  function drawRibbon(ctx, band, color, X, Y) {
    if (!band || !band.t || band.t.length < 2) return;
    function fillPair(lo, hi, alpha) {
      ctx.save(); ctx.fillStyle = color; ctx.globalAlpha = alpha;
      ctx.beginPath();
      for (var i = 0; i < band.t.length; i++) {
        if (i === 0) ctx.moveTo(X(band.t[i]), Y(hi[i]));
        else ctx.lineTo(X(band.t[i]), Y(hi[i]));
      }
      for (var j = band.t.length - 1; j >= 0; j--) ctx.lineTo(X(band.t[j]), Y(lo[j]));
      ctx.closePath(); ctx.fill(); ctx.restore();
    }
    fillPair(band.lo90, band.hi90, 0.14);
    fillPair(band.lo50, band.hi50, 0.24);
  }

  root.PhrenicCI = { posteriorBand: posteriorBand, predictiveBand: predictiveBand, drawRibbon: drawRibbon };
})(window);
