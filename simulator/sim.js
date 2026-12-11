/*
 * Breathing simulator engine.
 * JavaScript port of phrenic's simulate_respiration: the analytic and
 * mechanics breathing engines and the coupled sensor layer.
 * Source and licence: https://github.com/brain-body-cognition/phrenic/blob/main/LICENSE
 * PolyForm Noncommercial License 1.0.0.
 * Required Notice: Copyright (c) 2026 Shane Lindsay
 * Python remains the reference; _parity/check.py compares the two.
 */
(function (root) {
  "use strict";

  // phrenic presets.py MECHANICS_PRESETS and PRESET_SHARED_DEFAULTS.
  var BASE = {
    resistance_cmh2o_s_l: 4.0, rohrer_k2: 1.5, compliance_l_cmh2o: 0.10, exp_resistance_ratio: 1.0,
    volume_resistance_slope: 0.0, braking_tau_s: 0.44, ventilation_heterogeneity: 0.0, rc_fraction: 0.40,
    rc_ab_lag_s: -0.16, ar1_phi: 0.25, ar1_phi_depth: 0.50, drift_amp_frac: 0.06, post_sigh_pause_s: 0.50, post_sigh_scale: 0.85,
    periodic_cycle_s: 0.0, periodic_apnoea_frac: 0.25, obstructive_period_s: 0.0, obstructive_duration_s: 12.0
  };
  function preset(changes) { return Object.assign({}, BASE, changes); }
  var PRESETS = {
    quiet_rest: preset({}),
    seated_rest: preset({ rc_fraction: 0.60, rc_ab_lag_s: 0.06 }),
    slow_deep: preset({ braking_tau_s: 0.65, rc_fraction: 0.35, rc_ab_lag_s: -0.18 }),
    fast_stressed: preset({ braking_tau_s: 0.22, rc_fraction: 0.55, rc_ab_lag_s: 0.04 }),
    healthy_ageing: preset({ compliance_l_cmh2o: 0.11, rc_fraction: 0.45, rc_ab_lag_s: -0.14 }),
    mild_bronchoconstriction: preset({ resistance_cmh2o_s_l: 6.5, rohrer_k2: 2.0, exp_resistance_ratio: 1.35,
      volume_resistance_slope: 1.0, braking_tau_s: 0.28, ventilation_heterogeneity: 0.35, rc_fraction: 0.48, rc_ab_lag_s: -0.22 }),
    moderate_bronchoconstriction: preset({ resistance_cmh2o_s_l: 9.5, rohrer_k2: 2.5, exp_resistance_ratio: 1.45,
      volume_resistance_slope: 2.0, braking_tau_s: 0.20, ventilation_heterogeneity: 0.60, rc_fraction: 0.55, rc_ab_lag_s: -0.28 }),
    restrictive_stiff: preset({ resistance_cmh2o_s_l: 3.5, compliance_l_cmh2o: 0.042, braking_tau_s: 0.22, rc_fraction: 0.52, rc_ab_lag_s: -0.08 }),
    air_trapping: preset({ resistance_cmh2o_s_l: 8.5, rohrer_k2: 2.5, compliance_l_cmh2o: 0.16, exp_resistance_ratio: 1.55,
      volume_resistance_slope: 1.8, braking_tau_s: 0.18, ventilation_heterogeneity: 0.50, rc_fraction: 0.56, rc_ab_lag_s: -0.26 }),
    nrem_sleep: preset({ resistance_cmh2o_s_l: 4.8, braking_tau_s: 0.48, ar1_phi: 0.55, ar1_phi_depth: 0.60, drift_amp_frac: 0.02 }),
    rem_sleep: preset({ resistance_cmh2o_s_l: 4.5, braking_tau_s: 0.30, rc_fraction: 0.28, rc_ab_lag_s: -0.24, ar1_phi: 0.15, ar1_phi_depth: 0.25, drift_amp_frac: 0.08 }),
    cheyne_stokes: preset({ braking_tau_s: 0.35, periodic_cycle_s: 48.0, periodic_apnoea_frac: 0.25, drift_amp_frac: 0.02 }),
    obstructive_apnoea: preset({ resistance_cmh2o_s_l: 6.0, exp_resistance_ratio: 1.20, braking_tau_s: 0.32, rc_fraction: 0.42,
      rc_ab_lag_s: -0.20, obstructive_period_s: 40.0, obstructive_duration_s: 12.0 })
  };
  // Defaults for rate, depth and heart-rate swing when the caller leaves them unset (phrenic 0.6.0).
  var SHARED_DEFAULTS = {
    quiet_rest: { rate_sd_bpm: 2.0, vt_cv: 0.12, rsa_amp_bpm: 3.0 },
    seated_rest: { rsa_amp_bpm: 3.0 },
    slow_deep: { rate_bpm: 6.0, rate_sd_bpm: 0.35, vt_l: 0.85, vt_cv: 0.05, rsa_amp_bpm: 11.0 },
    fast_stressed: { rate_bpm: 22.0, rate_sd_bpm: 1.6, vt_l: 0.36, vt_cv: 0.10, rsa_amp_bpm: 3.0 },
    healthy_ageing: { rate_bpm: 14.0, vt_l: 0.46, rsa_amp_bpm: 0.8, mayer_amp_bpm: 3.0, ppg_pwa_scale: 0.60 },
    restrictive_stiff: { rate_bpm: 22.0, rate_sd_bpm: 0.8, vt_l: 0.32, vt_cv: 0.06, rsa_amp_bpm: 3.0 },
    nrem_sleep: { rate_bpm: 12.0, rate_sd_bpm: 0.25, vt_l: 0.46, vt_cv: 0.03, rsa_amp_bpm: 4.5 },
    rem_sleep: { rate_bpm: 16.0, rate_sd_bpm: 2.8, vt_l: 0.38, vt_cv: 0.24, rsa_amp_bpm: 3.5 },
    cheyne_stokes: { rate_bpm: 15.0, rate_sd_bpm: 0.4, vt_l: 0.48, vt_cv: 0.04, rsa_amp_bpm: 2.5 },
    obstructive_apnoea: { rate_bpm: 14.0, rate_sd_bpm: 0.6, vt_l: 0.48, vt_cv: 0.06, rsa_amp_bpm: 3.0 }
  };
  var MECH_KEYS = Object.keys(PRESETS.quiet_rest);

  // Python's round() rounds halves to the nearest even integer.
  function pyRound(x) {
    var f = Math.floor(x), d = x - f;
    if (d > 0.5) return f + 1;
    if (d < 0.5) return f;
    return f % 2 === 0 ? f : f + 1;
  }

  function makeRng(seed) {
    var s = (seed >>> 0) ^ 0x9e3779b9, spare = null;
    function uniform() {
      s = (s + 0x6d2b79f5) | 0;
      var t = Math.imul(s ^ (s >>> 15), 1 | s);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    }
    function normal() {
      if (spare !== null) { var keep = spare; spare = null; return keep; }
      var u, v, r;
      do { u = uniform() * 2 - 1; v = uniform() * 2 - 1; r = u * u + v * v; } while (r >= 1 || r === 0);
      var m = Math.sqrt(-2 * Math.log(r) / r);
      spare = v * m;
      return u * m;
    }
    return { uniform: uniform, normal: normal };
  }

  function clockGrid(duration, rate) {
    var m = Math.ceil(duration * rate), out = [];
    for (var i = 0; i < m; i++) { var t = i / rate; if (t < duration) out.push(t); }
    return Float64Array.from(out);
  }

  // np.interp for ascending query points: clamps at both ends.
  function interp(xq, xp, fp) {
    var out = new Float64Array(xq.length), j = 0, last = xp.length - 1;
    for (var i = 0; i < xq.length; i++) {
      var x = xq[i];
      if (x <= xp[0]) { out[i] = fp[0]; continue; }
      if (x >= xp[last]) { out[i] = fp[last]; continue; }
      if (xp[j] > x) j = 0;
      while (j < last - 1 && xp[j + 1] <= x) j++;
      var x0 = xp[j], x1 = xp[j + 1];
      out[i] = x1 === x0 ? fp[j] : fp[j] + (fp[j + 1] - fp[j]) * (x - x0) / (x1 - x0);
    }
    return out;
  }

  function searchLeft(arr, v) {
    var lo = 0, hi = arr.length;
    while (lo < hi) { var mid = (lo + hi) >> 1; if (arr[mid] < v) lo = mid + 1; else hi = mid; }
    return lo;
  }

  function quantile(arr, q) {
    var s = Float64Array.from(arr).sort(), pos = q * (s.length - 1), lo = Math.floor(pos);
    var hi = Math.min(lo + 1, s.length - 1);
    return s[lo] + (s[hi] - s[lo]) * (pos - lo);
  }

  function median(arr) {
    if (!arr.length) return NaN;
    var s = Float64Array.from(arr).sort(), m = s.length >> 1;
    return s.length % 2 ? s[m] : 0.5 * (s[m - 1] + s[m]);
  }

  function clip(x, lo, hi) { return x < lo ? lo : x > hi ? hi : x; }

  function windows(intervals, duration, fs, name) {
    var tol = 1e-9, msg = name + " must contain non-overlapping (start, duration) pairs in the run";
    var iv = intervals.map(function (p) { return [Number(p[0]), Number(p[1])]; })
      .sort(function (a, b) { return a[0] - b[0] || a[1] - b[1]; });
    iv.forEach(function (p) {
      if (!isFinite(p[0]) || !isFinite(p[1]) || p[0] < 0 || p[1] <= 0 || p[0] + p[1] > duration + tol) throw new Error(msg);
    });
    for (var i = 1; i < iv.length; i++) if (iv[i - 1][0] + iv[i - 1][1] > iv[i][0] + tol) throw new Error(msg);
    var w = [];
    iv.forEach(function (p) {
      var start = pyRound(p[0] * fs), end = pyRound((p[0] + p[1]) * fs);
      if (end <= start) throw new Error(name + " intervals must span at least one sample");
      if (w.length && start <= w[w.length - 1][1]) w[w.length - 1][1] = end; else w.push([start, end]);
    });
    return w;
  }

  // ---------------------------------------------------------------------
  // Lung and chest-wall mechanics (phrenic/mechanics.py)
  // ---------------------------------------------------------------------

  function effectiveResistance(dp, v, r1, er, vs) {
    var rp = dp >= 0 ? r1 : r1 * er;
    if (vs === 0) return rp;
    return rp * (1 + vs * Math.exp(-(v > 0 ? v : 0) / 0.22));
  }

  function flowFromState(pm, v, invC, r1, r2, er, vs, vscale) {
    var dp = pm - v * invC;
    if (dp === 0) return 0;
    var re = effectiveResistance(dp, v * (vscale || 1), r1, er, vs), a = Math.abs(dp);
    var mag = 2 * a / (re + Math.sqrt(re * re + 4 * r2 * a));
    return dp > 0 ? mag : -mag;
  }

  function inspiratoryShape(u) { return 0.5 * (1 - Math.cos(Math.PI * Math.pow(u, 0.60))); }

  function driveValue(elapsed, ti, te, pmax, btau) {
    if (elapsed <= 0 || elapsed >= ti + te || pmax <= 0) return 0;
    if (elapsed <= ti) return pmax * inspiratoryShape(elapsed / ti);
    if (btau <= 0 || te <= 0) return 0;
    var s = elapsed - ti, tb = Math.min(te, 2.5 * btau);
    if (s >= tb) return 0;
    return 0.5 * pmax * (1 + Math.cos(Math.PI * s / tb));
  }

  function splitChestWall(volume, flow, fs, rcf, lag, pmus, closed) {
    var n = volume.length, rc = new Float64Array(n), ab = new Float64Array(n), i, paradox = false;
    if (pmus && closed) for (i = 0; i < n; i++) if (closed[i] && pmus[i] > 0) { paradox = true; break; }
    if (lag === 0 && !paradox) {
      for (i = 0; i < n; i++) { rc[i] = rcf * volume[i]; ab[i] = (1 - rcf) * volume[i]; }
      return [rc, ab];
    }
    var gain = rcf * (1 - rcf) * lag, tau = lag !== 0 ? Math.max(0.06, 0.5 * Math.abs(lag)) : 0.06;
    var alpha = Math.exp(-(1 / fs) / tau), u = 0;
    rc[0] = rcf * volume[0]; ab[0] = (1 - rcf) * volume[0];
    for (i = 1; i < n; i++) {
      var target = gain * 0.5 * (flow[i - 1] + flow[i]);
      // An inspiratory effort against a closed airway pulls the ribcage in and pushes the abdomen out.
      if (paradox && closed[i] && pmus[i] > 0) target -= 0.020 * pmus[i];
      u = alpha * u + (1 - alpha) * target;
      rc[i] = rcf * volume[i] + u;
      ab[i] = (1 - rcf) * volume[i] - u;
    }
    return [rc, ab];
  }

  function glotticConductance(closed, fs) {
    var n = closed.length, g = new Float64Array(n), rampN = pyRound(0.06 * fs), any = false, i, k;
    for (i = 0; i < n; i++) { g[i] = closed[i] ? 0 : 1; if (closed[i]) any = true; }
    if (rampN <= 1 || !any) return g;
    for (i = 0; i < n - 1; i++) {
      if (closed[i] && !closed[i + 1]) {
        var r = i + 1, hi = Math.min(n, r + rampN);
        for (k = r; k < hi; k++) {
          if (closed[k]) break;
          var u = (k - r + 0.5) / rampN;
          g[k] = Math.min(g[k], 0.5 * (1 - Math.cos(Math.PI * u)));
        }
      }
    }
    return g;
  }

  // Unit parameters: one RC unit, or two parallel units (fast and slow) sharing P_mus and
  // total compliance, which reduces to the single unit as heterogeneity goes to zero.
  function lungUnits(prm) {
    var r1 = prm.resistance_cmh2o_s_l, r2 = prm.rohrer_k2, invC = 1 / prm.compliance_l_cmh2o;
    var er = prm.exp_resistance_ratio, vs = prm.volume_resistance_slope, het = prm.ventilation_heterogeneity || 0;
    if (het <= 0) return [{ r1: r1, r2: r2, invC: invC, er: er, vs: vs, vscale: 1, share: 1 }];
    return [
      { r1: 2 * r1 * (1 - 0.72 * het), r2: 4 * r2, invC: 2 * invC, er: 1 + (er - 1) * (1 - het), vs: vs * (1 - het), vscale: 2, share: 0.5 },
      { r1: 2 * r1 * (1 + 2.20 * het), r2: 4 * r2, invC: 2 * invC, er: 1 + (er - 1) * (1 + het), vs: vs * (1 + het), vscale: 2, share: 0.5 }
    ];
  }

  function unitSubsteps(u, fs) { return Math.max(1, Math.ceil(Math.max(500, 20 / (Math.min(u.r1, u.r1 * u.er) / u.invC)) / fs)); }

  // One RK4 step of one unit from sample i to i+1, with P_mus and conductance linear across the step.
  function stepUnit(u, v, p0, p1, g0, g1, fs) {
    if (g0 === 0 && g1 === 0) return v;
    var sub = unitSubsteps(u, fs), h = (1 / fs) / sub, dps = (p1 - p0) / sub, dgs = (g1 - g0) / sub;
    for (var s = 0; s < sub; s++) {
      var pa = p0 + dps * s, pmid = pa + 0.5 * dps, pb = pa + dps, ga = g0 + dgs * s, gm = ga + 0.5 * dgs, gbb = ga + dgs;
      var k1 = ga * flowFromState(pa, v, u.invC, u.r1, u.r2, u.er, u.vs, u.vscale);
      var k2 = gm * flowFromState(pmid, v + 0.5 * h * k1, u.invC, u.r1, u.r2, u.er, u.vs, u.vscale);
      var k3 = gm * flowFromState(pmid, v + 0.5 * h * k2, u.invC, u.r1, u.r2, u.er, u.vs, u.vscale);
      var k4 = gbb * flowFromState(pb, v + h * k3, u.invC, u.r1, u.r2, u.er, u.vs, u.vscale);
      v += (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4);
    }
    return v;
  }

  function unitFlow(u, v, pm, g, closed) {
    var dp = pm - v * u.invC;
    if (closed || dp === 0) return 0;
    var re = effectiveResistance(dp, v * u.vscale, u.r1, u.er, u.vs), a = Math.abs(dp);
    return g * (dp > 0 ? 1 : -1) * (2 * a / (re + Math.sqrt(re * re + 4 * u.r2 * a)));
  }

  function solveLung(pmus, closed, fs, prm, v0) {
    var n = pmus.length, units = lungUnits(prm), g = glotticConductance(closed, fs);
    var vol = new Float64Array(n), flow = new Float64Array(n), alv = new Float64Array(n), uf = [], uvs = [];
    units.forEach(function (u) {
      var uv = new Float64Array(n), q = new Float64Array(n), v = u.share * (v0 || 0), i;
      uv[0] = v;
      for (i = 0; i < n - 1; i++) { v = stepUnit(u, v, pmus[i], pmus[i + 1], g[i], g[i + 1], fs); uv[i + 1] = v; }
      for (i = 0; i < n; i++) { q[i] = unitFlow(u, uv[i], pmus[i], g[i], closed[i]); vol[i] += uv[i]; flow[i] += q[i]; }
      uf.push(q); uvs.push(uv);
    });
    var flowFast, flowSlow, volFast, volSlow;
    if (units.length === 1) {
      flowFast = new Float64Array(n); flowSlow = new Float64Array(n);
      volFast = new Float64Array(n); volSlow = new Float64Array(n);
      for (var j = 0; j < n; j++) {
        flowFast[j] = 0.5 * flow[j]; flowSlow[j] = 0.5 * flow[j];
        volFast[j] = 0.5 * vol[j]; volSlow[j] = 0.5 * vol[j];
      }
    } else { flowFast = uf[0]; flowSlow = uf[1]; volFast = uvs[0]; volSlow = uvs[1]; }
    var invC = 1 / prm.compliance_l_cmh2o;
    for (var k = 0; k < n; k++) alv[k] = vol[k] * invC - pmus[k];
    var split = splitChestWall(vol, flow, fs, prm.rc_fraction, prm.rc_ab_lag_s, pmus, closed);
    return { pmus: pmus, flow: flow, flowFast: flowFast, flowSlow: flowSlow, volFast: volFast, volSlow: volSlow, volume: vol, alveolar: alv, rc: split[0], ab: split[1] };
  }

  var calibrationCache = {};
  function calibratePeak(vt, period, duty, prm) {
    var key = [vt, period, duty, prm.resistance_cmh2o_s_l, prm.rohrer_k2, prm.compliance_l_cmh2o,
      prm.exp_resistance_ratio, prm.volume_resistance_slope, prm.braking_tau_s,
      prm.ventilation_heterogeneity || 0].join("|");
    if (calibrationCache[key] !== undefined) return calibrationCache[key];
    var calFs = 100, ti = period * duty, te = period - ti, cycles = 5;
    var nPer = Math.max(8, pyRound(period * calFs)), nTot = cycles * nPer + 1;
    var unit = new Float64Array(nTot), closed = new Uint8Array(nTot), j, c;
    for (c = 0; c < cycles; c++) for (j = 0; j < nPer; j++) unit[c * nPer + j] = driveValue(j / calFs, ti, te, 1, prm.braking_tau_s);
    var flat = Object.assign({}, prm, { rc_ab_lag_s: 0 });
    function delivered(pmax) {
      var p = new Float64Array(nTot);
      for (var i = 0; i < nTot; i++) p[i] = pmax * unit[i];
      var out = solveLung(p, closed, calFs, flat, 0), lo = Infinity, hi = -Infinity;
      for (i = (cycles - 1) * nPer; i < nTot; i++) { var v = out.volume[i]; if (v < lo) lo = v; if (v > hi) hi = v; }
      return hi - lo;
    }
    var lo = 0, hi = Math.max(vt / prm.compliance_l_cmh2o, 1);
    while (delivered(hi) < vt && hi < 500) hi *= 2;
    var result;
    if (delivered(hi) < vt) result = hi;
    else {
      for (var it = 0; it < 40 && hi - lo > 1e-7; it++) {
        var mid = 0.5 * (lo + hi);
        if (delivered(mid) < vt) lo = mid; else hi = mid;
      }
      result = 0.5 * (lo + hi);
    }
    calibrationCache[key] = result;
    return result;
  }

  function phaseAngle(rc, ab, lo, hi) {
    var n = hi - lo, i, mr = 0, ma = 0;
    if (n < 3) return 0;
    for (i = lo; i < hi; i++) { mr += rc[i]; ma += ab[i]; }
    mr /= n; ma /= n;
    var sr = 0, sa = 0, cov = 0, area = 0;
    for (i = lo; i < hi; i++) {
      var r = rc[i] - mr, a = ab[i] - ma;
      sr += r * r; sa += a * a; cov += r * a;
      if (i < hi - 1) area += r * ((ab[i + 1] - ma) - a) - a * ((rc[i + 1] - mr) - r);
    }
    sr = Math.sqrt(sr / n); sa = Math.sqrt(sa / n);
    if (sr <= 1e-12 || sa <= 1e-12) return 0;
    var ang = Math.acos(clip(cov / n / (sr * sa), -1, 1)) * 180 / Math.PI;
    return area >= 0 ? ang : -ang;
  }

  function extractMechanicsTruth(flow, volume, rc, ab, meta, fs, duration) {
    var n = flow.length, onsets = [], records = [], i, k;
    meta.forEach(function (m) {
      var s = m.drive_start, e = Math.min(n - 1, m.drive_end), on = s;
      for (k = s; k <= e; k++) if (flow[k] > 1e-6) { on = k; break; }
      onsets.push(on);
    });
    for (i = 0; i < meta.length; i++) {
      var m = meta[i], endIdx = i + 1 < meta.length ? onsets[i + 1] : m.drive_end;
      if (endIdx > pyRound(duration * fs) || endIdx >= n) continue;
      var startIdx = onsets[i];
      if (endIdx <= startIdx + 3) continue;
      var searchHi = Math.min(endIdx, m.hold_start !== null ? m.hold_start + 1 : endIdx);
      var peakRel = 0, peakQ = -Infinity;
      for (k = startIdx; k <= searchHi; k++) if (flow[k] > peakQ) { peakQ = flow[k]; peakRel = k - startIdx; }
      if (peakQ <= 1e-6) continue;
      var inspEnd, expStart;
      if (m.hold_start !== null) { inspEnd = m.hold_start; expStart = Math.min(endIdx, m.hold_end); }
      else {
        inspEnd = endIdx;
        for (k = startIdx + peakRel; k <= endIdx; k++) if (flow[k] <= 0) { inspEnd = k; break; }
        expStart = inspEnd;
      }
      var peakExp = -Infinity, tPef = 0;
      for (k = expStart; k <= endIdx; k++) if (-flow[k] > peakExp) { peakExp = -flow[k]; tPef = k - expStart; }
      var expEnd = expStart, tptef = NaN;
      if (peakExp > 1e-6) {
        var floor = Math.max(0.02, 0.05 * peakExp);
        for (k = endIdx; k >= expStart; k--) if (-flow[k] >= floor) { expEnd = k; break; }
        tptef = tPef / Math.max(1, endIdx - expStart);
      }
      var vt = 0;
      for (k = startIdx; k < inspEnd; k++) vt += 0.5 * (Math.max(flow[k], 0) + Math.max(flow[k + 1], 0)) / fs;
      records.push({
        start_s: startIdx / fs, insp_end_s: inspEnd / fs, exp_start_s: expStart / fs, exp_end_s: expEnd / fs,
        end_s: endIdx / fs, duration_s: (endIdx - startIdx) / fs, vt_l: vt, is_sigh: m.is_sigh,
        peak_pmus_cmh2o: m.peak_pmus, end_exp_volume_l: volume[endIdx], tptef_te: tptef,
        rc_ab_phase_deg: phaseAngle(rc, ab, startIdx, endIdx + 1)
      });
    }
    return records;
  }

  function mechanicsCore(p, n, holds, sighs, swallows, obstructive, rng) {
    var fs = p.fs, duty = p.duty_cycle, basePmax;
    if (p.peak_pmus_cmh2o === null || p.peak_pmus_cmh2o === undefined) basePmax = calibratePeak(p.vt_l, 60 / p.rate_bpm, duty, p);
    else basePmax = p.peak_pmus_cmh2o;
    var minimum = Math.max(4, Math.ceil(2 / duty), Math.ceil(3 / (1 - duty)));
    if (60 * fs / p.rate_bpm < minimum) throw new Error("Breath period is too short for the duty cycle and sample rate");
    var pmus = new Float64Array(n + 1), closed = new Uint8Array(n + 1), sighWindows = [], meta = [];
    var queue = holds.map(function (h) { return h.slice(); });
    var start = 0, v0 = 0, sigma = Math.sqrt(Math.log1p(p.vt_cv * p.vt_cv));
    var innov = Math.sqrt(Math.max(0, 1 - p.ar1_phi * p.ar1_phi));
    var zRate = rng.normal(), zAmp = rng.normal(), dRate = rng.normal(), dAmp = rng.normal();
    var prevStart = 0, prevSigh = false, postPause = pyRound(p.post_sigh_pause_s * fs), idx;
    // Obstructive apnoeas: explicit windows, or a repeating schedule snapped to breath onsets.
    var occ = obstructive.map(function (w) { return w.slice(); }), arousal = 0;
    var nextOcc = !occ.length && p.obstructive_period_s > 0 && p.obstructive_duration_s > 0 ? 0.35 * p.obstructive_period_s : null;
    var occLen = pyRound(p.obstructive_duration_s * fs);
    while (start < n) {
      if (start > 0) {
        zRate = p.ar1_phi * zRate + innov * rng.normal();
        zAmp = p.ar1_phi * zAmp + innov * rng.normal();
        var a = Math.exp(-((start / fs) - prevStart) / 50), sOu = Math.sqrt(Math.max(0, 1 - a * a));
        dRate = a * dRate + sOu * rng.normal();
        dAmp = a * dAmp + sOu * rng.normal();
      }
      prevStart = start / fs;
      var rateDrift = p.rate_sd_bpm > 0 ? 1 + 0.5 * p.drift_amp_frac * clip(dRate, -2.5, 2.5) : 1;
      var ampDrift = p.vt_cv > 0 ? 1 + p.drift_amp_frac * clip(dAmp, -2.5, 2.5) : 1;
      var rate = clip(p.rate_bpm * rateDrift + p.rate_sd_bpm * zRate, p.rate_bpm / 4, 60 * fs / minimum);
      var period = Math.max(pyRound(minimum), pyRound(60 * fs / rate));
      var ti = Math.min(period - 2, Math.max(2, pyRound(period * duty))), te = period - ti;
      var holdStart = null, holdEnd = null;
      if (queue.length) {
        var anchor = queue[0][0], stop = queue[0][1];
        if (anchor < start) throw new Error("Hold intervals are too close to fit the requested breath phase");
        var minTi = Math.max(2, pyRound(0.25 * ti), Math.min(ti, pyRound(0.25 * fs)));
        var minTe = Math.max(2, pyRound(0.25 * te), Math.min(te, pyRound(0.25 * fs)));
        if (p.hold_phase === "trough" && anchor <= start + 1.5 * period) {
          queue.shift();
          if (anchor === start && start === 0) { start = stop; continue; }
          var avail = anchor - start;
          if (avail < minTi + minTe) throw new Error("Trough hold is too close to fit inspiration and expiration");
          ti = Math.min(avail - minTe, Math.max(minTi, pyRound(avail * duty)));
          te = avail - ti + (stop - anchor);
        } else if (p.hold_phase === "peak" && anchor <= start + period + ti / 2) {
          queue.shift();
          if (queue.length) {
            var room = queue[0][0] - stop - minTi;
            if (room < minTe) throw new Error("Peak holds are too close to fit expiration and inspiration");
            te = Math.min(te, room);
          }
          if (anchor === start && start === 0) {
            v0 = p.vt_l;
            for (idx = 0; idx < Math.min(stop, n + 1); idx++) closed[idx] = 1;
            start = stop + te;
            continue;
          }
          ti = anchor - start;
          if (ti < minTi) throw new Error("Peak hold is too close to fit inspiration");
          holdStart = anchor; holdEnd = stop;
        }
      }
      var end = holdStart !== null ? holdEnd + te : start + ti + te, sigh = false;
      if (nextOcc !== null && start / fs >= nextOcc && start / fs < p.duration_s - 2) {
        var hiOcc = Math.min(n, start + occLen);
        if (hiOcc > start + 2) occ.push([start, hiOcc]);
        nextOcc = start / fs + p.obstructive_period_s;
      }
      for (var q = 0; q < sighs.length; q++) if (sighs[q] >= start / fs && sighs[q] < end / fs) sigh = true;
      if (sigh) {
        if (holdStart === null && postPause > 0) {
          var maxExtra = queue.length ? queue[0][0] - end - ti : postPause;
          var extra = Math.max(0, Math.min(postPause, maxExtra));
          te += extra; end += extra;
        }
        sighWindows.push([start / fs, Math.min(end / fs, p.duration_s)]);
      }
      var recovery = prevSigh && !sigh ? p.post_sigh_scale : 1;
      var scale = ampDrift * Math.exp(-0.5 * sigma * sigma + sigma * zAmp) * (sigh ? p.sigh_scale : recovery);
      // Cheyne-Stokes: prescribed waxing and waning drive with a central apnoea in each cycle.
      if (p.periodic_cycle_s > 0) {
        var phi = (((start + 0.5 * period) / fs) % p.periodic_cycle_s) / p.periodic_cycle_s, active = Math.max(0.05, 1 - p.periodic_apnoea_frac);
        scale = phi >= active ? 0 : scale * 1.60 * Math.sin(Math.PI * phi / active);
      }
      // Effort escalates through an obstructive apnoea, then two arousal breaths.
      var mid = Math.min(n, start + Math.floor(ti / 2)), inOcc = null;
      for (var w = 0; w < occ.length; w++) if (occ[w][0] <= mid && mid < occ[w][1]) { inOcc = occ[w]; break; }
      if (inOcc) { scale *= 1.15 + 0.85 * (mid - inOcc[0]) / Math.max(1, inOcc[1] - inOcc[0]); arousal = 2; }
      else if (arousal > 0) { scale *= arousal === 2 ? 1.65 : 1.30; arousal--; }
      var pmax = basePmax * scale;
      if (holdStart !== null) {
        for (idx = start; idx < Math.min(holdStart, n + 1); idx++) pmus[idx] = pmax * inspiratoryShape((idx - start) / ti);
        for (idx = holdStart; idx < Math.min(holdEnd, n + 1); idx++) closed[idx] = 1;
      } else {
        var tiS = ti / fs, teS = te / fs;
        for (idx = start; idx < Math.min(end + 1, n + 1); idx++) pmus[idx] = driveValue((idx - start) / fs, tiS, teS, pmax, p.braking_tau_s);
      }
      meta.push({ drive_start: start, drive_peak: start + ti, drive_end: end, hold_start: holdStart, hold_end: holdEnd, peak_pmus: pmax, is_sigh: sigh });
      prevSigh = sigh;
      start = end;
    }
    var swLen = Math.max(1, pyRound(0.6 * fs)), swallowWindows = [];
    swallows.forEach(function (t) {
      var lo = pyRound(t * fs), hi = Math.min(n + 1, lo + swLen);
      for (idx = lo; idx < hi; idx++) { closed[idx] = 1; pmus[idx] = 0; }
      swallowWindows.push([lo / fs, hi / fs]);
    });
    occ.forEach(function (wnd) { for (idx = wnd[0]; idx < Math.min(wnd[1], n + 1); idx++) closed[idx] = 1; });
    var out = solveLung(pmus, closed, fs, p, v0);
    out.truth = extractMechanicsTruth(out.flow, out.volume, out.rc, out.ab, meta, fs, p.duration_s);
    out.closed = closed;
    out.sighWindows = sighWindows;
    out.swallowWindows = swallowWindows;
    out.basePmax = basePmax;
    out.obstructiveWindows = occ.map(function (wnd) { return [wnd[0] / fs, Math.min(wnd[1], n) / fs]; });
    return out;
  }

  // ---------------------------------------------------------------------
  // Analytic engine (simulate_respiration with model="analytic")
  // ---------------------------------------------------------------------

  function lobe(flow, start, end, depth, fs, skew) {
    var len = end - start + 1, shape = new Float64Array(len), i, area = 0;
    for (i = 0; i < len; i++) {
      var u = len === 1 ? 0 : i / (len - 1), s = Math.sin(Math.PI * u);
      shape[i] = s * s * (1 + skew * (1 - 2 * u));
    }
    shape[0] = 0; shape[len - 1] = 0;
    for (i = 0; i < len - 1; i++) area += 0.5 * (shape[i] + shape[i + 1]) / fs;
    var k = depth / area, stop = Math.min(end + 1, flow.length);
    for (i = 0; start + i < stop; i++) flow[start + i] += shape[i] * k;
  }

  function analyticCore(p, n, holds, sighs, rng) {
    var fs = p.fs, duty = p.duty_cycle, ip = pyRound(p.inh_pause_s * fs), ep = pyRound(p.exp_pause_s * fs);
    var minimum = Math.max(ip + ep + 4, 2 / duty, (ip + ep + 3) / (1 - duty));
    if (60 * fs / p.rate_bpm < minimum) throw new Error("Breath period is too short for the duty cycle, pauses and sample rate");
    var flow = new Float64Array(n + 1), records = [], sighWindows = [], queue = holds.map(function (h) { return h.slice(); });
    var start = 0, v0 = 0, sigma = Math.sqrt(Math.log1p(p.vt_cv * p.vt_cv));
    while (start < n) {
      var rate = clip(p.rate_bpm + p.rate_sd_bpm * rng.normal(), p.rate_bpm / 4, 60 * fs / minimum);
      var period = Math.max(pyRound(minimum), pyRound(60 * fs / rate));
      var ti = Math.min(period - ip - ep - 2, Math.max(2, pyRound(period * duty)));
      var te = period - ti - ip - ep, inh = ip, exp = ep;
      if (queue.length) {
        var anchor = queue[0][0], stop = queue[0][1];
        if (anchor < start) throw new Error("Hold intervals are too close to fit the requested breath phase");
        var minTi = Math.max(2, pyRound(0.25 * ti), Math.min(ti, pyRound(0.25 * fs)));
        var minTe = Math.max(2, pyRound(0.25 * te), Math.min(te, pyRound(0.25 * fs)));
        if (p.hold_phase === "trough" && anchor <= start + 1.5 * period) {
          queue.shift();
          if (anchor === start && start === 0) { start = stop; continue; }
          var avail = anchor - start, spare = avail - minTi - minTe;
          if (spare < 0) throw new Error("Trough hold is too close to fit inspiration and expiration");
          inh = Math.min(ip, spare);
          exp = Math.min(ep, spare - inh);
          ti = Math.min(avail - inh - exp - minTe, Math.max(minTi, pyRound(avail * duty)));
          te = avail - ti - inh - exp;
          exp += stop - anchor;
        } else if (p.hold_phase === "peak" && anchor <= start + period + ti / 2) {
          queue.shift();
          ti = anchor - start;
          if (queue.length) {
            var room = queue[0][0] - stop - minTi;
            if (room < minTe) throw new Error("Peak holds are too close to fit expiration and inspiration");
            inh = Math.min(ip, Math.max(0, room - te));
            te = Math.min(te, room - inh);
            exp = Math.min(ep, room - inh - te);
          }
          if (anchor === start && start === 0) {
            v0 = p.vt_l;
            lobe(flow, stop + inh, stop + inh + te, -v0, fs, 0.45);
            start = stop + inh + te + exp;
            continue;
          }
          if (ti < minTi) throw new Error("Peak hold is too close to fit inspiration");
          inh += stop - anchor;
        }
      }
      var inspEnd = start + ti, expStart = inspEnd + inh, expEnd = expStart + te, end = expEnd + exp, sigh = false;
      for (var q = 0; q < sighs.length; q++) if (sighs[q] >= start / fs && sighs[q] < end / fs) sigh = true;
      if (sigh) sighWindows.push([start / fs, Math.min(end / fs, p.duration_s)]);
      var depth = p.vt_l * Math.exp(-sigma * sigma / 2 + sigma * rng.normal()) * (sigh ? p.sigh_scale : 1);
      lobe(flow, start, inspEnd, depth, fs, -0.15);
      lobe(flow, expStart, expEnd, -depth, fs, 0.45);
      if (end <= p.duration_s * fs + 1e-12) records.push({ start: start, insp_end: inspEnd, exp_start: expStart, end: end, vt_l: depth, is_sigh: sigh });
      start = end;
    }
    var volume = new Float64Array(n + 1);
    volume[0] = v0;
    for (var i = 1; i <= n; i++) volume[i] = volume[i - 1] + 0.5 * (flow[i - 1] + flow[i]) / fs;
    return { flow: flow, volume: volume, records: records, sighWindows: sighWindows, swallowWindows: [] };
  }

  // ---------------------------------------------------------------------
  // Sensor layer (simulate.py _synthesize_sensors and helpers)
  // ---------------------------------------------------------------------

  // Broadband VLF/LF vasomotor spectrum matching phrenic 0.6.0 sensors._mayer_wave.
  var MAYER_SPEC = (function () {
    var freqs = [], w = [], ss = 0, i;
    var grid = [0.008, 0.014, 0.021, 0.030, 0.042, 0.055, 0.068, 0.078, 0.086, 0.095, 0.104, 0.114, 0.126, 0.140, 0.156];
    for (i = 0; i < grid.length; i++) {
      var f = grid[i];
      var red = 0.48 / (1 + Math.pow(f / 0.021, 2));
      var lf = Math.exp(-0.5 * Math.pow((f - 0.095) / 0.032, 2));
      var wi = Math.sqrt(red + lf) / Math.sqrt(1 + Math.pow(f / 0.17, 8));
      freqs.push(f); w.push(wi); ss += wi * wi;
    }
    var norm = Math.sqrt(0.5 * ss);
    for (i = 0; i < w.length; i++) w[i] /= norm;
    return { freqs: freqs, weights: w };
  })();

  function mayerWave(clock, rng) {
    var freqs = MAYER_SPEC.freqs, w = MAYER_SPEC.weights, phases = [], i, k;
    for (i = 0; i < freqs.length; i++) phases.push(rng.uniform() * 2 * Math.PI);
    var out = new Float64Array(clock.length);
    for (k = 0; k < clock.length; k++) {
      var s = 0;
      for (i = 0; i < freqs.length; i++) s += w[i] * Math.sin(2 * Math.PI * freqs[i] * clock[k] + phases[i]);
      out[k] = clip(s, -2.5, 2.5);
    }
    return out;
  }

  // Arterial pulse template matching cardiopulm.py _PULSE (PCHIP over beat phase [0, 1]).
  var BP_PULSE_MEAN = 0.3712;
  var arterialPulse = (function () {
    var x = [0, 0.045, 0.13, 0.23, 0.36, 0.40, 0.47, 0.63, 0.82, 1];
    var y = [0, 0.20, 1, 0.80, 0.49, 0.34, 0.44, 0.28, 0.12, 0];
    var n = x.length, h = [], delta = [], m = new Float64Array(n), i;
    for (i = 0; i < n - 1; i++) { h.push(x[i + 1] - x[i]); delta.push((y[i + 1] - y[i]) / h[i]); }
    for (i = 1; i < n - 1; i++) {
      if (delta[i - 1] * delta[i] <= 0) m[i] = 0;
      else {
        var w1 = 2 * h[i] + h[i - 1], w2 = h[i] + 2 * h[i - 1];
        m[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
      }
    }
    m[0] = ((2 * h[0] + h[1]) * delta[0] - h[0] * delta[1]) / (h[0] + h[1]);
    if (m[0] * delta[0] <= 0) m[0] = 0;
    else if (Math.abs(m[0]) > 3 * Math.abs(delta[0])) m[0] = 3 * delta[0];
    m[n - 1] = ((2 * h[n - 2] + h[n - 3]) * delta[n - 2] - h[n - 2] * delta[n - 3]) / (h[n - 2] + h[n - 3]);
    if (m[n - 1] * delta[n - 2] <= 0) m[n - 1] = 0;
    else if (Math.abs(m[n - 1]) > 3 * Math.abs(delta[n - 2])) m[n - 1] = 3 * delta[n - 2];
    return function (phi) {
      var u = phi - Math.floor(phi);
      var k = 0;
      while (k < n - 2 && u > x[k + 1]) k++;
      var hk = h[k], t = (u - x[k]) / hk, t2 = t * t, t3 = t2 * t;
      return (2 * t3 - 3 * t2 + 1) * y[k] + (t3 - 2 * t2 + t) * hk * m[k] +
        (-2 * t3 + 3 * t2) * y[k + 1] + (t3 - t2) * hk * m[k + 1];
    };
  })();

  // Severinghaus (1979) O2 dissociation curve and its monotone inverse (cardiopulm.py).
  function saturation(pO2) {
    var p = Math.max(0.1, pO2), b = p * p * p + 150 * p;
    return 100 * b / (b + 23400);
  }
  function invertSaturation(pct) {
    var lo = 0.1, hi = 600, i;
    for (i = 0; i < 48; i++) {
      var mid = 0.5 * (lo + hi);
      if (saturation(mid) < pct) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  // Shared stateful two-pool CO2 + cortical BOLD + alveolar O2/SpO2 engine (gas.py & cardiopulm.py).
  function GasAndO2(fs, opts) {
    var o = opts || {};
    this.fs = fs; this.dt = 1 / fs;
    this.vAlv = o.v_alv_l || 2.8; this.vStore = o.v_store_l || 18.0;
    this.qCard = o.cardiac_output_l_min || 5.0;
    this.etco2 = o.etco2_mmhg || 38.0;
    this.cvr = o.cvr_pct_per_mmhg !== undefined ? o.cvr_pct_per_mmhg : 0.45;
    this.boldLag = o.bold_lag_s !== undefined ? o.bold_lag_s : 5.0;
    this.boldTau = o.bold_tau_s || 3.5;
    this.spo2Base = o.spo2_baseline_pct || 97.0;
    this.spo2Delay = o.spo2_delay_s !== undefined ? o.spo2_delay_s : 12.0;
    this.po2Rest = invertSaturation(this.spo2Base);
    this.beta = 0.0055; this.pbDry = 713.0;
    this.gBlood = (this.qCard / 60) * this.beta;
    this.invVa = this.pbDry / this.vAlv; this.invVs = 1 / (this.vStore * this.beta);
    this.metabolicScale = o.metabolic_scale || 1.0;
    var quietVent = (0.50 - 0.15) * 14 / 60;
    this.quietVent = quietVent;
    this.vco2 = (o.vco2_l_s || (quietVent * this.metabolicScale * (this.etco2 / this.pbDry)));
    this.pa = this.etco2; this.pv = this.etco2 + this.vco2 / this.gBlood; this.art = this.etco2;
    this.vInh = 0; this.z1 = 0; this.z2 = 0;
    this.o2 = this.po2Rest; this.o2Art = this.po2Rest; this.spo2Avg = this.spo2Base;
    this.paDelayN = Math.max(1, Math.round(this.boldLag * fs));
    this.paHist = new Float64Array(this.paDelayN + 2); this.paHist.fill(this.etco2); this.paIdx = 0;
    this.spo2DelayN = Math.max(1, Math.round(this.spo2Delay * fs));
    this.spo2Hist = new Float64Array(this.spo2DelayN + 2); this.spo2Hist.fill(this.spo2Base); this.spo2Idx = 0;
    this.spo2DispNoise = 0;
  }
  GasAndO2.prototype.step = function (q, deadSpaceL, pInspMmhg, metabolicScale, rng, noiseLevel) {
    var dt = this.dt, qf = 0, ds = deadSpaceL || 0.15;
    if (q > 0) {
      var vNext = this.vInh + q * dt;
      if (vNext > ds) qf = Math.min(q, (vNext - Math.max(this.vInh, ds)) / dt);
      this.vInh = vNext;
    } else {
      this.vInh = 0;
    }
    var mScale = metabolicScale || 1.0;
    var vco2 = this.quietVent * mScale * (this.etco2 / this.pbDry);
    var pIn = pInspMmhg || 0;
    var sub = Math.max(1, Math.ceil(dt / 0.02)), h = dt / sub, s;
    for (s = 0; s < sub; s++) {
      var flux = this.gBlood * (this.pv - this.pa);
      this.pa = Math.max(10.0, this.pa + h * this.invVa * (flux - qf * ((this.pa - pIn) / this.pbDry)));
      this.pv = Math.max(15.0, this.pv + h * this.invVs * (vco2 - flux));
    }
    var aArt = Math.exp(-dt / 1.5);
    this.art = aArt * this.art + (1 - aArt) * this.pa;
    this.paHist[this.paIdx % this.paHist.length] = this.art;
    var delayedPa = this.paHist[(this.paIdx - this.paDelayN + this.paHist.length * 4) % this.paHist.length];
    this.paIdx++;
    var dPa = delayedPa - this.etco2;
    var aB = Math.exp(-dt / this.boldTau);
    this.z1 = aB * this.z1 + (1 - aB) * dPa;
    this.z2 = aB * this.z2 + (1 - aB) * this.z1;
    var bold = this.cvr * this.z2;

    // Alveolar O2 store & Severinghaus SpO2 (cardiopulm.py spo2_from_state).
    var grad = 55.0, uptake = grad * (this.quietVent * mScale) / this.vAlv;
    var washIn = qf / this.vAlv, exch = washIn + 1 / 60;
    var frac = -Math.expm1(-exch * dt);
    this.o2 = Math.max(1.0, this.o2 + frac * (this.po2Rest - this.o2) + (grad * washIn - uptake) * frac / exch);
    var aO2 = Math.exp(-dt / 0.8);
    this.o2Art = this.po2Rest + aO2 * (this.o2Art - this.po2Rest) + (1 - aO2) * (this.o2 - this.po2Rest);
    var aPr = Math.exp(-dt / 4.0);
    this.spo2Avg = this.spo2Base + aPr * (this.spo2Avg - this.spo2Base) + (1 - aPr) * (saturation(this.o2Art) - this.spo2Base);
    this.spo2Hist[this.spo2Idx % this.spo2Hist.length] = this.spo2Avg;
    var spo2Clean = this.spo2Hist[(this.spo2Idx - this.spo2DelayN + this.spo2Hist.length * 4) % this.spo2Hist.length];
    this.spo2Idx++;
    var nz = noiseLevel || 0;
    if (rng && nz > 0) {
      var aN = Math.exp(-dt / 4.0);
      this.spo2DispNoise = aN * this.spo2DispNoise + Math.sqrt(Math.max(0, 1 - aN * aN)) * 8 * nz * rng.normal();
    } else this.spo2DispNoise = 0;
    var spo2Pct = clip(Math.round(spo2Clean + this.spo2DispNoise), 50, 100);
    return { paco2: this.art, bold: bold, pao2: this.o2Art, spo2True: spo2Clean, spo2Pct: spo2Pct };
  };

  // Stateful arterial pressure, sympathetic vasoconstriction & baroreflex (cardiopulm.py).
  function VascularLoop(fs, opts) {
    var o = opts || {};
    this.fs = fs; this.dt = 1 / fs;
    this.tone = 0; this.slowLp = 0; this.flowFrac = 0;
    this.delayN = Math.max(1, Math.round(1.75 * fs));
    this.mapHist = new Float64Array(this.delayN + 2);
    var sbp = o.bp_sbp_mmhg || 119.0, dbp = o.bp_dbp_mmhg || 61.0;
    this.restMap = dbp + BP_PULSE_MEAN * (sbp - dbp);
    this.mapHist.fill(this.restMap); this.idx = 0;
  }
  VascularLoop.prototype.step = function (p, paco2, mayerVal, expansionVal, intrinsicHr) {
    var dt = this.dt;
    var sbp = p.bp_sbp_mmhg || 119.0, dbp = p.bp_dbp_mmhg || 61.0;
    var mayerGain = (p.bp_mayer_mmhg !== undefined ? p.bp_mayer_mmhg : 0.67) / 0.67;
    var dip = p.bp_resp_dip_mmhg !== undefined ? p.bp_resp_dip_mmhg : 3.3;
    var stiff = p.arterial_stiffness || 1.0;
    var slow = mayerGain * mayerVal;
    var aLp = Math.exp(-2 * Math.PI * 0.05 * dt);
    this.slowLp = aLp * this.slowLp + (1 - aLp) * slow;
    var resDrift = 4.5 * this.slowLp;
    var dGain = (0.37 / 0.67 - BP_PULSE_MEAN) / (1 - BP_PULSE_MEAN);
    var sysDip = -0.57 * dip * clip(expansionVal, -1.5, 1.5);
    var pp = (sbp - dbp) * (1 + 0.12 * Math.max(0, stiff - 1));
    var high = dbp + pp + resDrift + slow + sysDip;
    var low = dbp + resDrift + dGain * slow + 0.2 * sysDip;
    var restMap = dbp + BP_PULSE_MEAN * pp;
    var pulseP = Math.max(10, high - low);
    var baseMap = low + BP_PULSE_MEAN * pulseP;

    var sympGain = p.symp_vasoconstriction_gain || 0;
    var et0 = p.etco2_mmhg || 38.0;
    var targetTone = sympGain > 0 ? 0.5 * Math.tanh(2 * sympGain * Math.max(0, paco2 - et0)) : 0;
    var aTone = Math.exp(-dt / 4.0);
    this.tone = aTone * this.tone + (1 - aTone) * targetTone;
    var map = baseMap + restMap * this.tone;

    var baroGain = p.baroreflex_gain_bpm_per_mmhg || 0;
    var hrChange = 0;
    if (baroGain > 0) {
      var delayedMap = this.mapHist[(this.idx - this.delayN + this.mapHist.length * 4) % this.mapHist.length];
      var err = delayedMap - restMap;
      var lower = Math.max(-20.0, 25.0 - intrinsicHr);
      hrChange = clip(-baroGain * err, lower, 20.0);
      map += restMap * (1 + this.tone) * this.flowFrac;
      var relax = -Math.expm1(-dt / 3.0);
      this.flowFrac += relax * (hrChange / Math.max(25, p.heart_rate_bpm || 68) - this.flowFrac);
    } else {
      this.flowFrac *= Math.exp(-dt / 3.0);
    }
    this.mapHist[this.idx % this.mapHist.length] = map;
    this.idx++;
    var dbpOut = map - BP_PULSE_MEAN * pulseP;
    var sbpOut = dbpOut + pulseP;
    return { tone: this.tone, map: map, sbp: sbpOut, dbp: dbpOut, pp: pulseP, hrChange: hrChange };
  };

  // Tier 2 AC-belt hypothesis contrast (phrenic/hypotheses.py score_flat_belt).
  function scoreAcFlatHypotheses(samples, fs, hpHz) {
    var n = samples ? samples.length : 0;
    if (n < 6) return null;
    var tau = 1 / (2 * Math.PI * Math.max(0.005, hpHz || 0.05));
    var mean = 0, i;
    for (i = 0; i < n; i++) mean += samples[i];
    mean /= n;
    var y0 = samples[0], sseConst = 0, ssePeak = 0, sseTrough = 0;
    var peakPred = new Float64Array(n), troughPred = new Float64Array(n), constPred = new Float64Array(n);
    var aPeak = Math.max(0.05, y0), aTrough = Math.min(-0.05, y0);
    for (i = 0; i < n; i++) {
      var e = Math.exp(-(i / fs) / tau);
      peakPred[i] = aPeak * e;
      troughPred[i] = aTrough * e;
      constPred[i] = mean;
      var dc = samples[i] - constPred[i], dp = samples[i] - peakPred[i], dt2 = samples[i] - troughPred[i];
      sseConst += dc * dc; ssePeak += dp * dp; sseTrough += dt2 * dt2;
    }
    var varEst = Math.max(1e-5, Math.min(sseConst, ssePeak, sseTrough) / n * 2.5);
    var llPeak = -0.5 * ssePeak / varEst, llTrough = -0.5 * sseTrough / varEst, llLoose = -0.5 * sseConst / varEst;
    var mx = Math.max(llPeak, llTrough, llLoose);
    var wP = Math.exp(llPeak - mx), wT = Math.exp(llTrough - mx), wL = Math.exp(llLoose - mx), z = wP + wT + wL;
    var post = { peak_hold: wP / z, trough_hold: wT / z, loose_strap: wL / z };
    var winner = post.peak_hold >= post.trough_hold && post.peak_hold >= post.loose_strap ? "peak_hold"
      : post.trough_hold >= post.loose_strap ? "trough_hold" : "loose_strap";
    return { winner: winner, posterior: post, peakPred: peakPred, troughPred: troughPred, constPred: constPred };
  }

  function gauss(t, c, w) { var z = (t - c) / w; return Math.exp(-0.5 * z * z); }

  // Capnography (phrenic/sensors.py): upwind advection through a dead-space tube, or a
  // branched tree (40% trachea, 30% fast and 30% slow bronchi) when the lung has two units.
  function advect(tube, dvBin, dv, pin) {
    var m = tube.length, steps, rem, i;
    if (dv > 0) {
      steps = Math.floor(dv / dvBin);
      if (steps >= m) tube.fill(pin);
      else {
        if (steps > 0) { for (i = m - 1; i >= steps; i--) tube[i] = tube[i - steps]; for (i = 0; i < steps; i++) tube[i] = pin; }
        rem = (dv - steps * dvBin) / dvBin;
        if (rem > 0) { for (i = m - 1; i >= 1; i--) tube[i] = (1 - rem) * tube[i] + rem * tube[i - 1]; tube[0] = (1 - rem) * tube[0] + rem * pin; }
      }
    } else if (dv < 0) {
      var edv = -dv;
      steps = Math.floor(edv / dvBin);
      if (steps >= m) tube.fill(pin);
      else {
        if (steps > 0) { for (i = 0; i < m - steps; i++) tube[i] = tube[i + steps]; for (i = m - steps; i < m; i++) tube[i] = pin; }
        rem = (edv - steps * dvBin) / dvBin;
        if (rem > 0) { for (i = 0; i < m - 1; i++) tube[i] = (1 - rem) * tube[i] + rem * tube[i + 1]; tube[m - 1] = (1 - rem) * tube[m - 1] + rem * pin; }
      }
    }
    return tube[0];
  }

  // One branched tree for every lung (40% trachea feeding 30% fast and 30% slow bronchi);
  // heterogeneity narrows the slow branch and raises its alveolar CO2.
  function Capno(deadSpace, het, fs) {
    var vd = Math.max(deadSpace, 0.02), h = Math.max(0, het || 0), hc = Math.min(h, 0.75);
    this.dt = 1 / fs; this.mixA = Math.exp(-this.dt / 0.12); this.y = 0; this.cum = 0;
    this.dvT = 0.40 * vd / 12;
    this.dvF = 0.30 * vd * (1 + 0.5 * hc) / 10; this.dvS = 0.30 * vd * (1 - 0.5 * hc) / 10;
    this.trach = new Float64Array(12); this.bf = new Float64Array(10); this.bs = new Float64Array(10);
    this.pf = 38 - 3.5 * hc; this.ps = 38 + 22 * h;
  }
  Capno.prototype.step = function (qf, qs, paco2Now, pInspNow) {
    var dt = this.dt, c, dvt = (qf + qs) * dt, last = this.trach.length - 1;
    var baseP = paco2Now !== undefined && isFinite(paco2Now) ? paco2Now : 38;
    var pIn = pInspNow || 0;
    if (dvt > 0) this.cum = 0; else if (dvt < 0) this.cum += -dvt;
    var grad = -0.5 + Math.min(1, this.cum / 0.5);
    if (dvt > 0) advect(this.trach, this.dvT, dvt, pIn);
    var car = this.trach[last];
    var cf = advect(this.bf, this.dvF, qf * dt, qf > 0 ? car : (baseP + (this.pf - 38)) + grad);
    var cs = advect(this.bs, this.dvS, qs * dt, qs > 0 ? car : (baseP + (this.ps - 38)) + grad);
    if (dvt < 0) {
      var ef = Math.max(0, -qf), es = Math.max(0, -qs), tot = ef + es;
      c = advect(this.trach, this.dvT, dvt, tot > 1e-9 ? (ef * cf + es * cs) / tot : car);
    } else c = this.trach[0];
    this.y = (1 - this.mixA) * c + this.mixA * this.y;
    return this.y;
  };

  function capnogram(p, fs, flowFast, flowSlow, het, n, rng, paco2Arr) {
    var cap = new Capno(p.dead_space_l, het, fs), mixed = new Float64Array(n), out = new Float64Array(n), i;
    for (i = 0; i < n; i++) mixed[i] = cap.step(flowFast[i], flowSlow[i], paco2Arr ? paco2Arr[i] : (p.etco2_mmhg || 38), 0);
    var shift = Math.max(0, pyRound(p.capno_delay_s * fs));
    for (i = shift; i < n; i++) out[i] = mixed[i - shift];
    for (i = 0; i < n; i++) {
      if (p.noise_level > 0) out[i] += p.noise_level * 0.4 * 38 * rng.normal();
      out[i] = Math.max(0, out[i]);
    }
    return out;
  }

  function thermistor(p, fs, flow, n, rng) {
    var out = new Float64Array(n), y = 0, i, a = p.thermistor_tau_s > 0 ? Math.exp(-(1 / fs) / p.thermistor_tau_s) : 0, mean = 0, ss = 0;
    for (i = 0; i < n; i++) { y = p.thermistor_tau_s > 0 ? (1 - a) * flow[i] + a * y : flow[i]; out[i] = y; mean += flow[i]; }
    mean /= n;
    for (i = 0; i < n; i++) ss += (flow[i] - mean) * (flow[i] - mean);
    var scale = Math.max(0.2, Math.sqrt(ss / n));
    if (p.noise_level > 0) for (i = 0; i < n; i++) out[i] += p.noise_level * scale * rng.normal();
    return out;
  }

  function addPulses(arr, time, beats, a, b, centre, width, gain) {
    for (var k = 0; k < beats.length; k++) {
      var lo = searchLeft(time, beats[k] + a), hi = searchLeft(time, beats[k] + b);
      for (var i = lo; i < hi; i++) arr[i] += gain * gauss(time[i] - beats[k], centre, width);
    }
  }

  function impedance(p, rc, time, beats, n, rng) {
    var chest = rc.subarray(0, n), med = median(chest), z = new Float64Array(n), i;
    for (i = 0; i < n; i++) z[i] = 1.4 * (chest[i] - med);
    addPulses(z, time, beats, 0.02, 0.42, 0.14, 0.06, -0.08);
    if (p.noise_level > 0) for (i = 0; i < n; i++) z[i] += p.noise_level * 0.5 * rng.normal();
    return z;
  }

  function megCoils(p, volume, time, fs, beats, n, rng) {
    var med = median(volume.subarray(0, n)), ap = new Float64Array(n), pitch = new Float64Array(n), a = Math.exp(-(1 / fs) / 0.06), y = 0, i;
    for (i = 0; i < n; i++) { var vr = volume[i] - med; ap[i] = 0.22 * vr; y = (1 - a) * vr + a * y; pitch[i] = 0.14 * y; }
    addPulses(ap, time, beats, 0.05, 0.40, 0.16, 0.05, 0.015);
    addPulses(pitch, time, beats, 0.05, 0.40, 0.16, 0.05, 0.010);
    if (p.noise_level > 0) {
      var ad = Math.exp(-(1 / fs) / 30), c = Math.sqrt(1 - ad * ad), dA = new Float64Array(n), dP = new Float64Array(n), s = 0;
      var ds = Math.min(1, p.noise_level / 0.01);
      for (i = 0; i < n; i++) { s = c * rng.normal() + ad * s; dA[i] = s; }
      s = 0;
      for (i = 0; i < n; i++) { s = c * rng.normal() + ad * s; dP[i] = s; }
      for (i = 0; i < n; i++) ap[i] += 0.025 * ds * dA[i] + p.noise_level * 0.15 * rng.normal();
      for (i = 0; i < n; i++) pitch[i] += 0.018 * ds * dP[i] + p.noise_level * 0.10 * rng.normal();
    }
    return [ap, pitch];
  }

  // Delayed cortical BOLD wave: rolling 6 s respiratory variation convolved with the
  // Birn et al. (2008) respiration response function, sampled on the MRI volume clock.
  var RRF = (function () {
    var out = [], mx = 0, i;
    for (i = 0; i <= 80; i++) { var t = i / 2, r = 0.6 * Math.pow(t, 2.1) * Math.exp(-t / 1.6) - 0.0023 * Math.pow(t, 3.54) * Math.exp(-t / 4.25); out.push(r); mx = Math.max(mx, Math.abs(r)); }
    return out.map(function (r) { return r / mx; });
  })();
  function boldFromVolume(volume, time, fs, volTime) {
    var n = time.length, m = Math.ceil((time[n - 1] + 0.5 / fs) / 0.5), grid = new Float64Array(m), i, j;
    for (i = 0; i < m; i++) grid[i] = i * 0.5;
    var vg = interp(grid, time, volume), win = 12, pad = 6, padded = new Float64Array(m + win - 1);
    for (i = 0; i < padded.length; i++) padded[i] = vg[clip(i - pad, 0, m - 1)];
    var rv = new Float64Array(m), c1 = 0, c2 = 0;
    for (i = 0; i < win; i++) { c1 += padded[i]; c2 += padded[i] * padded[i]; }
    for (j = 0; j < m; j++) {
      if (j > 0) { var add = padded[j + win - 1], drop = padded[j - 1]; c1 += add - drop; c2 += add * add - drop * drop; }
      var mean = c1 / win;
      rv[j] = Math.sqrt(Math.max(0, c2 / win - mean * mean));
    }
    var med = median(rv), bg = new Float64Array(m);
    for (j = 0; j < m; j++) {
      var s = 0;
      for (i = 0; i <= Math.min(j, 80); i++) s += (rv[j - i] - med) * RRF[i];
      bg[j] = s / 2;
    }
    var out = interp(volTime, grid, bg);
    for (i = 0; i < out.length; i++) out[i] *= 1.6;
    return out;
  }

  function sensors(p, time, latent, flow, volume, beltSource, pmus, includePpg, rng, extra) {
    var n = time.length, fs = p.fs, vt = p.vt_l, i;
    var pressure = new Float64Array(n), pScale = Math.pow(vt * p.rate_bpm / (60 * p.duty_cycle), 2);
    for (i = 0; i < n; i++) pressure[i] = Math.sign(flow[i]) * flow[i] * flow[i] + 0.1 + p.noise_level * pScale * rng.normal();
    var a = Math.exp(-2 * Math.PI * p.ac_highpass_hz / fs), belt = new Float64Array(n), prevX = 0, prevY = 0;
    for (i = 0; i < n; i++) {
      var y = a * beltSource[i] - a * prevX + a * prevY;
      prevX = beltSource[i]; prevY = y;
      belt[i] = y;
    }
    for (i = 0; i < n; i++) belt[i] += p.noise_level * vt * rng.normal();
    var rail = p.belt_clip_quantile === null || p.belt_clip_quantile === undefined ? null : quantile(belt, p.belt_clip_quantile);
    var clipped = new Uint8Array(n);
    if (rail !== null) for (i = 0; i < n; i++) if (belt[i] >= rail) { clipped[i] = 1; belt[i] = rail; }
    var loose = windows(p.loose_intervals_s || [], p.duration_s, fs, "loose_intervals_s");
    loose.forEach(function (w) {
      var hold = belt[Math.max(0, w[0] - 1)];
      for (var k = w[0]; k < Math.min(w[1], n); k++) { belt[k] = hold; clipped[k] = 0; }
    });
    var shotTime = clockGrid(p.duration_s, p.mri_shots_per_tr / p.mri_tr_s), volTime = [];
    for (i = 0; i < shotTime.length; i += p.mri_shots_per_tr) volTime.push(shotTime[i]);
    volTime = Float64Array.from(volTime);
    var pe = new Float64Array(volume.length);
    for (i = 0; i < volume.length; i++) pe[i] = volume[i] * p.mri_pe_scale_mm_per_l * p.mri_polarity;

    var ecgTime = clockGrid(p.duration_s, p.ecg_fs), vInterp = interp(ecgTime, latent, volume);
    var vFloor = extra.mechanics ? quantile(volume, 0.05) : 0;
    var expansion = new Float64Array(ecgTime.length);
    for (i = 0; i < ecgTime.length; i++) expansion[i] = 2 * (vInterp[i] - vFloor) / vt - 1;
    var mayer = p.mayer_amp_bpm > 0 ? mayerWave(ecgTime, rng) : new Float64Array(ecgTime.length);

    // Causal two-pool CO2 + BOLD + alveolar O2/SpO2 + vascular/baroreflex loop on the lung clock.
    var gasEng = new GasAndO2(fs, p);
    var vascEng = new VascularLoop(fs, p);
    var paco2 = new Float64Array(n), boldNative = new Float64Array(n), pao2 = new Float64Array(n);
    var spo2True = new Float64Array(n), spo2Pct = new Float64Array(n);
    var bpMap = new Float64Array(n), bpSbp = new Float64Array(n), bpDbp = new Float64Array(n);
    var vascularTone = new Float64Array(n), hrBaro = new Float64Array(n);
    var mayerLung = interp(time, ecgTime, mayer), expLung = interp(time, ecgTime, expansion);
    for (i = 0; i < n; i++) {
      var gRes = gasEng.step(flow[i], p.dead_space_l, 0, p.metabolic_scale || 1.0, rng, p.noise_level);
      paco2[i] = gRes.paco2; boldNative[i] = gRes.bold; pao2[i] = gRes.pao2;
      spo2True[i] = gRes.spo2True; spo2Pct[i] = gRes.spo2Pct;
      var intrHr = p.heart_rate_bpm + p.rsa_amp_bpm * clip(expLung[i], -1, 1) + p.mayer_amp_bpm * mayerLung[i];
      var vRes = vascEng.step(p, gRes.paco2, mayerLung[i], expLung[i], intrHr);
      bpMap[i] = vRes.map; bpSbp[i] = vRes.sbp; bpDbp[i] = vRes.dbp;
      vascularTone[i] = vRes.tone; hrBaro[i] = vRes.hrChange;
    }
    var hrBaroEcg = (p.baroreflex_gain_bpm_per_mmhg > 0) ? interp(ecgTime, time, hrBaro) : null;

    var cycles = new Float64Array(ecgTime.length), prevHr = 0;
    for (i = 0; i < ecgTime.length; i++) {
      var hr = Math.max(25, p.heart_rate_bpm + p.rsa_amp_bpm * clip(expansion[i], -1, 1) + p.mayer_amp_bpm * mayer[i] + (hrBaroEcg ? hrBaroEcg[i] : 0)) / 60;
      cycles[i] = i === 0 ? 0 : cycles[i - 1] + 0.5 * (prevHr + hr) * (ecgTime[i] - ecgTime[i - 1]);
      prevHr = hr;
    }
    var half = [];
    for (var c = 0.5; c < cycles[cycles.length - 1]; c += 1) half.push(c);
    var beats = interp(Float64Array.from(half), cycles, ecgTime);
    var ampAtBeats = interp(beats, ecgTime, expansion), ecg = new Float64Array(ecgTime.length);
    for (i = 0; i < ecg.length; i++) ecg[i] = p.noise_level * rng.normal();
    var comps = [[-0.17, 0.028, 0.12, 0], [-0.025, 0.009, -0.17, 1], [0, 0.012, 1, 1], [0.028, 0.012, -0.25, 1], [0.24, 0.06, 0.30, 0]];
    for (var b = 0; b < beats.length; b++) {
      var beat = beats[b], amp = 1 + p.qrs_mod_depth * ampAtBeats[b];
      var lo = searchLeft(ecgTime, beat - 0.27), hi = searchLeft(ecgTime, beat + 0.48);
      for (var k = lo; k < hi; k++) {
        var t = ecgTime[k] - beat, sum = 0;
        for (var m = 0; m < comps.length; m++) sum += comps[m][2] * (comps[m][3] ? amp : 1) * gauss(t, comps[m][0], comps[m][1]);
        ecg[k] += sum;
      }
    }

    // Continuous arterial BP waveform on lung clock (cardiopulm.py bp_from_state).
    var bp = new Float64Array(n), rr0 = 60 / Math.max(25, p.heart_rate_bpm);
    var anchors = [];
    if (beats.length) {
      var rFirst = beats.length >= 2 ? beats[1] - beats[0] : rr0;
      var rLast = beats.length >= 2 ? beats[beats.length - 1] - beats[beats.length - 2] : rr0;
      anchors.push(beats[0] - rFirst);
      for (i = 0; i < beats.length; i++) anchors.push(beats[i]);
      anchors.push(beats[beats.length - 1] + rLast);
    } else anchors = [-rr0 / 2, rr0 / 2];
    var ancIdx = Float64Array.from(anchors.map(function (_, j) { return j; })), ancArr = Float64Array.from(anchors);
    var bpPh = interp(time, ancArr, ancIdx);
    for (i = 0; i < n; i++) {
      var sh = beats.length ? arterialPulse(bpPh[i]) : 0;
      bp[i] = bpDbp[i] + (bpSbp[i] - bpDbp[i]) * sh + (p.noise_level > 0 ? 10 * p.noise_level * rng.normal() : 0);
    }

    var out = {
      pressure: pressure, belt: belt, clipped: clipped, rail: rail, looseWindows: loose,
      mriVolTime: volTime, mriVol: interp(volTime, latent, pe), mriSubTime: shotTime, mriSub: interp(shotTime, latent, pe), pe: pe,
      ecgTime: ecgTime, ecg: ecg, beats: beats,
      paco2: paco2, boldCo2: interp(volTime, time, boldNative), pao2: pao2, spo2True: spo2True, spo2: spo2Pct,
      bp: bp, bpSbp: bpSbp, bpDbp: bpDbp, bpMap: bpMap, vascularTone: vascularTone, hrBaro: hrBaro
    };
    if (includePpg) {
      var vMid = median(volume), vClock = interp(time, latent, volume), expP = new Float64Array(n);
      for (i = 0; i < n; i++) expP[i] = 2 * (vClock[i] - vMid) / vt;
      var expBeats = interp(beats, time, expP), mayerPpg = interp(time, ecgTime, mayer), mayerBeats = interp(beats, time, mayerPpg);
      var effort = pmus ? interp(beats, latent, pmus) : null, ppg = new Float64Array(n);
      var pttMs = new Float64Array(beats.length), pulseAmp = new Float64Array(beats.length);
      var stiff = p.arterial_stiffness || 1.0, stiffScale = 1 / Math.sqrt(Math.max(0.25, stiff));
      var effPwa = (p.ppg_pwa_scale || 1.0) * stiffScale, basePtt = 0.20 * stiffScale;
      var dicLag = 0.22 * stiffScale, refAmp = clip(0.38 * (1 + 0.25 * (stiff - 1)), 0.20, 0.65);
      var sysW = clip(0.065 * (1 + 0.20 * (stiff - 1)), 0.045, 0.11);
      var areaScale = (0.065 + 0.38 * 0.10) / (sysW + refAmp * 0.10);
      var toneBeats = interp(beats, time, vascularTone);
      for (i = 0; i < n; i++) ppg[i] = -0.08 * clip(expP[i], -1.5, 1.5) + p.noise_level * rng.normal();
      for (b = 0; b < beats.length; b++) {
        var eb = clip(expBeats[b], -1.5, 1.5), riav, ptt;
        if (effort) { var ef = clip(effort[b] / 7.5, 0, 3); riav = effPwa * (0.020 * eb + 0.070 * ef); ptt = basePtt + 0.010 * ef - 0.006 * mayerBeats[b]; }
        else { riav = effPwa * (0.055 * eb); ptt = basePtt + 0.008 * eb - 0.006 * mayerBeats[b]; }
        var resRatio = 1 + toneBeats[b];
        var pa = clip(1 - riav - 0.05 * p.mayer_amp_bpm * mayerBeats[b], 0.30, 1.45) * areaScale / resRatio;
        ptt /= Math.sqrt(resRatio);
        var lo2 = searchLeft(time, beats[b] + 0.02), hi2 = searchLeft(time, beats[b] + 0.75);
        pttMs[b] = 1000 * ptt; pulseAmp[b] = pa;
        for (k = lo2; k < hi2; k++) {
          var tt = time[k] - beats[b];
          ppg[k] += pa * (gauss(tt, ptt, sysW) + refAmp * gauss(tt, ptt + dicLag, 0.10));
        }
      }
      out.ppg = ppg;
      out.pulseTransit = pttMs; out.pulseAmp = pulseAmp;
      var het = extra.het || 0, nz = p.noise_level;
      var half = extra.flowFast ? null : Float64Array.from(flow, function (q) { return 0.5 * q; });
      out.capno = capnogram(p, fs, extra.flowFast || half, extra.flowSlow || half, het, n, rng, paco2);
      out.therm = thermistor(p, fs, flow, n, rng);
      out.imped = impedance(p, extra.rc, time, beats, n, rng);
      var mc = megCoils(p, volume, time, fs, beats, n, rng);
      out.megAp = mc[0]; out.megPitch = mc[1];
      out.bold = out.boldCo2;
      if (nz > 0) for (i = 0; i < out.bold.length; i++) out.bold[i] += nz * 2 * rng.normal();
    }
    return out;
  }

  // ---------------------------------------------------------------------
  // Entry point
  // ---------------------------------------------------------------------

  function resolveMechanics(p) {
    var base = PRESETS[p.preset || "quiet_rest"];
    if (!base) throw new Error("Unknown mechanics preset " + p.preset);
    var out = {};
    MECH_KEYS.forEach(function (k) { out[k] = p[k] === null || p[k] === undefined ? base[k] : p[k]; });
    return out;
  }

  function simulate(input) {
    var p = Object.assign({
      duration_s: 180, fs: 100, rate_bpm: null, rate_sd_bpm: null, duty_cycle: 0.40, inh_pause_s: 0.15,
      exp_pause_s: 0.40, vt_l: null, vt_cv: null, sigh_times_s: [], sigh_scale: 2.2, hold_intervals_s: [],
      hold_phase: "trough", ac_highpass_hz: 0.05, belt_clip_quantile: null, loose_intervals_s: [],
      mri_tr_s: 1.5, mri_shots_per_tr: 8, mri_pe_scale_mm_per_l: 1.2, mri_polarity: 1, ecg_fs: 500,
      heart_rate_bpm: 68, rsa_amp_bpm: null, qrs_mod_depth: 0.20, obstructive_intervals_s: [], noise_level: 0.01, seed: 0,
      model: null, preset: null, peak_pmus_cmh2o: null, mayer_amp_bpm: null, swallow_times_s: [],
      capno_delay_s: 2.0, dead_space_l: 0.15, thermistor_tau_s: 0.70,
      etco2_mmhg: 38.0, chemo_gain: 0.0, chemo_delay_s: 4.0, chemo_tau_s: 18.0,
      arterial_stiffness: 1.0, ppg_pwa_scale: null, baroreflex_gain_bpm_per_mmhg: 0.0, symp_vasoconstriction_gain: 0.0,
      bp_sbp_mmhg: 119.0, bp_dbp_mmhg: 61.0, bp_mayer_mmhg: 0.67, bp_resp_dip_mmhg: 3.3,
      spo2_baseline_pct: 97.0, spo2_delay_s: 12.0, metabolic_scale: 1.0
    }, input);
    if (!p.model) p.model = p.preset ? "mechanics" : "analytic";
    var shared = p.model === "mechanics" && p.preset ? SHARED_DEFAULTS[p.preset] || {} : {};
    [["rate_bpm", 14], ["rate_sd_bpm", 2.0], ["vt_l", 0.5], ["vt_cv", 0.12], ["rsa_amp_bpm", 3.0], ["mayer_amp_bpm", p.model === "mechanics" ? 2.5 : 0], ["ppg_pwa_scale", 1.0]].forEach(function (d) {
      if (p[d[0]] === null || p[d[0]] === undefined) p[d[0]] = shared[d[0]] !== undefined ? shared[d[0]] : d[1];
    });
    if (!(p.duty_cycle > 0 && p.duty_cycle < 1)) throw new Error("Expected 0 < duty_cycle < 1");
    if (p.rsa_amp_bpm >= p.heart_rate_bpm) throw new Error("RSA amplitude must be below heart rate");
    if (p.model === "mechanics") Object.assign(p, resolveMechanics(p));
    if (p.model === "mechanics" && !(p.ventilation_heterogeneity >= 0 && p.ventilation_heterogeneity < 1)) throw new Error("ventilation_heterogeneity must lie in [0, 1)");
    var fs = p.fs, time = clockGrid(p.duration_s, fs), n = time.length, latent = new Float64Array(n + 1), i;
    for (i = 0; i <= n; i++) latent[i] = i / fs;
    var holds = windows(p.hold_intervals_s, p.duration_s, fs, "hold_intervals_s");
    [["sigh_times_s", p.sigh_times_s], ["swallow_times_s", p.swallow_times_s]].forEach(function (e) {
      e[1].forEach(function (t) { if (!isFinite(t) || t < 0 || t >= p.duration_s) throw new Error(e[0] + " must contain finite times within the run"); });
    });
    var rng = makeRng(p.seed), core, beltSource;
    if (p.model === "mechanics") {
      if (!(p.periodic_apnoea_frac >= 0 && p.periodic_apnoea_frac < 0.9)) throw new Error("periodic_apnoea_frac must lie in [0, 0.9)");
      core = mechanicsCore(p, n, holds, p.sigh_times_s, p.swallow_times_s,
        windows(p.obstructive_intervals_s || [], p.duration_s, fs, "obstructive_intervals_s"), rng);
      beltSource = new Float64Array(n);
      for (i = 0; i < n; i++) beltSource[i] = core.ab[i] / (1 - p.rc_fraction);
    } else {
      core = analyticCore(p, n, holds, p.sigh_times_s, rng);
      var split = splitChestWall(core.volume, core.flow, fs, p.rc_fraction === undefined ? 0.4 : p.rc_fraction, p.rc_ab_lag_s || 0);
      core.rc = split[0]; core.ab = split[1];
      beltSource = core.volume.subarray(0, n);
    }
    var sens = sensors(p, time, latent, core.flow, core.volume, beltSource, p.model === "mechanics" ? core.pmus : null, true, rng,
      { rc: core.rc, flowFast: core.flowFast, flowSlow: core.flowSlow, het: p.model === "mechanics" ? p.ventilation_heterogeneity : 0, mechanics: p.model === "mechanics" });
    return {
      params: p, time: time, latent: latent, fs: fs, n: n,
      flow: core.flow.subarray(0, n), volume: core.volume.subarray(0, n), volumeLatent: core.volume,
      pmus: core.pmus ? core.pmus.subarray(0, n) : null,
      rc: core.rc.subarray(0, n), ab: core.ab.subarray(0, n), beltSource: beltSource,
      truth: core.truth || null, records: core.records || null,
      sighWindows: core.sighWindows, swallowWindows: core.swallowWindows, obstructiveWindows: core.obstructiveWindows || [],
      holdWindows: holds.map(function (h) { return [h[0] / fs, h[1] / fs]; }),
      basePmax: core.basePmax || null,
      pressure: sens.pressure, belt: sens.belt, clipped: sens.clipped, rail: sens.rail,
      looseWindows: sens.looseWindows.map(function (w) { return [w[0] / fs, w[1] / fs]; }),
      mriVolTime: sens.mriVolTime, mriVol: sens.mriVol, mriSubTime: sens.mriSubTime, mriSub: sens.mriSub,
      pe: sens.pe.subarray(0, n), ecgTime: sens.ecgTime, ecg: sens.ecg, beats: sens.beats, ppg: sens.ppg,
      pulseTransit: sens.pulseTransit || null, pulseAmp: sens.pulseAmp || null,
      closed: core.closed ? core.closed.subarray(0, n) : null,
      alveolar: core.alveolar ? core.alveolar.subarray(0, n) : null,
      volFast: core.volFast ? core.volFast.subarray(0, n) : null,
      volSlow: core.volSlow ? core.volSlow.subarray(0, n) : null,
      capno: sens.capno, therm: sens.therm, imped: sens.imped, megAp: sens.megAp, megPitch: sens.megPitch, bold: sens.bold,
      paco2: sens.paco2, boldCo2: sens.boldCo2, pao2: sens.pao2, spo2True: sens.spo2True, spo2: sens.spo2,
      bp: sens.bp, bpSbp: sens.bpSbp, bpDbp: sens.bpDbp, bpMap: sens.bpMap, vascularTone: sens.vascularTone, hrBaro: sens.hrBaro
    };
  }

  function breathSummary(sim) {
    var fs = sim.fs, rows = [];
    if (sim.truth) {
      rows = sim.truth.map(function (r) {
        return { start: r.start_s, end: r.end_s, duration: r.duration_s, vt: r.vt_l, sigh: r.is_sigh,
          tptef: r.tptef_te, vee: r.end_exp_volume_l, phase: r.rc_ab_phase_deg, pmus: r.peak_pmus_cmh2o };
      });
    } else if (sim.records) {
      rows = sim.records.map(function (r) {
        var peak = -Infinity, tp = 0, k;
        for (k = r.exp_start; k < Math.min(r.end, sim.n); k++) if (-sim.flow[k] > peak) { peak = -sim.flow[k]; tp = k - r.exp_start; }
        var end = Math.min(r.end, sim.n - 1);
        return { start: r.start / fs, end: r.end / fs, duration: (r.end - r.start) / fs, vt: r.vt_l, sigh: r.is_sigh,
          tptef: tp / Math.max(1, r.end - r.exp_start), vee: sim.volume[end], phase: phaseAngle(sim.rc, sim.ab, r.start, end + 1), pmus: null };
      });
    }
    var normal = rows.filter(function (r) { return !r.sigh; });
    function med(key) { return median(normal.map(function (r) { return r[key]; }).filter(function (v) { return v !== null && isFinite(v); })); }
    return {
      breaths: rows,
      rate: median(normal.map(function (r) { return 60 / r.duration; })),
      vt: med("vt"), tptef: med("tptef"), vee: med("vee"), phase: med("phase"), pmus: med("pmus")
    };
  }

  var api = {
    PRESETS: PRESETS, SHARED_DEFAULTS: SHARED_DEFAULTS, MECH_KEYS: MECH_KEYS, simulate: simulate, breathSummary: breathSummary, median: median,
    // Shared equations for the live, sample-by-sample engine in stream.js.
    _internal: {
      pyRound: pyRound, makeRng: makeRng, clip: clip, quantile: quantile, median: median, gauss: gauss,
      effectiveResistance: effectiveResistance, flowFromState: flowFromState, inspiratoryShape: inspiratoryShape,
      driveValue: driveValue, calibratePeak: calibratePeak, phaseAngle: phaseAngle
      , lungUnits: lungUnits, stepUnit: stepUnit, unitFlow: unitFlow, Capno: Capno, boldFromVolume: boldFromVolume, searchLeft: searchLeft,
      MAYER_SPEC: MAYER_SPEC, BP_PULSE_MEAN: BP_PULSE_MEAN, arterialPulse: arterialPulse,
      saturation: saturation, invertSaturation: invertSaturation, GasAndO2: GasAndO2, VascularLoop: VascularLoop, scoreAcFlatHypotheses: scoreAcFlatHypotheses
    }
  };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.BreathSim = api;
})(typeof globalThis !== "undefined" ? globalThis : this);

