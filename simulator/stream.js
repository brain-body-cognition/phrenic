/*
 * Live breathing simulator: the lung, chest-wall and sensor equations from sim.js
 * (a port of phrenic), run one sample at a time. Settings act on the next breaths
 * and events can be added while it runs.
 */
(function (root) {
  "use strict";
  var S = root.BreathSim || (typeof require !== "undefined" ? require("./sim.js") : null);
  var I = S._internal, KEEP_S = 150, ECG_FS = 500;

  function Ring(cap, Type) { this.cap = cap; this.a = new (Type || Float64Array)(cap); }
  Ring.prototype.get = function (i) { return this.a[i % this.cap]; };
  Ring.prototype.set = function (i, v) { this.a[i % this.cap] = v; };
  Ring.prototype.add = function (i, v) { this.a[i % this.cap] += v; };
  Ring.prototype.slice = function (i0, i1, Type) {
    var n = Math.max(0, i1 - i0), out = new (Type || Float64Array)(n);
    for (var k = 0; k < n; k++) out[k] = this.a[(i0 + k) % this.cap];
    return out;
  };

  var MAYER_F = I.MAYER_SPEC.freqs, MAYER_W = I.MAYER_SPEC.weights;
  var QRS = [[-0.17, 0.028, 0.12, 0], [-0.025, 0.009, -0.17, 1], [0, 0.012, 1, 1], [0.028, 0.012, -0.25, 1], [0.24, 0.06, 0.30, 0]];

  function LiveStream(p) { this.reset(p); }
  var L = LiveStream.prototype;

  L.reset = function (p) {
    var fs = p.fs, i, names = ["flow", "vol", "pmus", "rc", "ab", "pres", "beltSrc", "beltRaw", "belt", "ppg", "g",
      "capMix", "capno", "therm", "imp", "megAp", "megPitch",
      "paco2", "boldSig", "pao2", "spo2", "spo2True", "bp", "bpSbp", "bpDbp", "bpMap", "vascTone", "hrBaro"];
    this.p = p; this.fs = fs; this.seed = p.seed;
    this.cap = Math.ceil(fs * KEEP_S);
    for (i = 0; i < names.length; i++) this[names[i]] = new Ring(this.cap);
    this.clipped = new Ring(this.cap, Uint8Array);
    this.closed = new Ring(this.cap, Uint8Array);
    this.ecg = new Ring(Math.ceil(ECG_FS * KEEP_S));
    this.rng = I.makeRng(p.seed);
    this.mayerPh = [];
    for (i = 0; i < MAYER_F.length; i++) this.mayerPh.push(this.rng.uniform() * 2 * Math.PI);
    this.zRate = this.rng.normal(); this.zAmp = this.rng.normal(); this.dRate = this.rng.normal(); this.dAmp = this.rng.normal();
    this.first = true; this.prevStartS = 0; this.prevSigh = false; this.plan = null; this.finish = null; this.basePmax = null;
    this.pending = { sigh: false, hold: false, swallow: false, loose: false, obstruct: false, co2step: false };
    this.occ = null; this.occW = []; this.nextOcc = null; this.arousal = 0;
    this.swallow = null; this.loose = null; this.co2Step = null; this.co2W = []; this.lastRelease = -1;
    this.gasEng = new I.GasAndO2(fs, p);
    this.vascEng = new I.VascularLoop(fs, p);
    this.sensedCo2 = p.etco2_mmhg || 38.0;
    this.u = 0; this.bx = 0; this.by = 0; this.rail = null; this.railQ = undefined; this.nextRail = 0;
    this.volMid = 0; this.volFloor = 0; this.nextMid = 0; this.uv = null;
    this.nextShotT = 0; this.shotInVol = 0; this.mri = [];
    this.ecgN = 0; this.cycles = 0; this.prevHr = 0; this.nextHalf = 0.5; this.ecgClear = -1; this.pulseClear = -1; this.lastBeatT = -10; this.vFast = 0; this.vSlow = 0;
    this.capEng = null; this.capKey = null; this.thermY = 0; this.flowMs = 0.04; this.rcMid = 0; this.pitchY = 0; this.driftAp = 0; this.driftPi = 0;
    this.sighW = []; this.holdW = []; this.swallowW = []; this.looseW = []; this.breaths = []; this.beats = []; this.pulses = [];
    this.n = 0;
  };

  L.time = function () { return this.n > 0 ? (this.n - 1) / this.fs : 0; };
  L.trigger = function (name) { this.pending[name] = true; };
  L.advanceTo = function (t) { var lim = Math.floor(t * this.fs + 1e-9); while (this.n <= lim) this.step(); };
  L.mayer = function (t) {
    var s = 0;
    for (var i = 0; i < MAYER_F.length; i++) s += MAYER_W[i] * Math.sin(2 * Math.PI * MAYER_F[i] * t + this.mayerPh[i]);
    return I.clip(s, -2.5, 2.5);
  };
  L.interpRing = function (ring, t, k) {
    var x = t * this.fs, i0 = Math.floor(x);
    if (i0 >= k) return ring.get(k);
    if (i0 < 0) return ring.get(0);
    return ring.get(i0) + (ring.get(i0 + 1) - ring.get(i0)) * (x - i0);
  };

  // Plan one breath from the current settings (mechanicsCore in sim.js, with events triggered live).
  L.newPlan = function (start) {
    var p = this.p, fs = this.fs, rng = this.rng, duty = p.duty_cycle;
    var minimum = Math.max(4, Math.ceil(2 / duty), Math.ceil(3 / (1 - duty)));
    var sigma = Math.sqrt(Math.log1p(p.vt_cv * p.vt_cv)), innov = Math.sqrt(Math.max(0, 1 - p.ar1_phi * p.ar1_phi));
    if (!this.first) {
      this.zRate = p.ar1_phi * this.zRate + innov * rng.normal();
      this.zAmp = p.ar1_phi * this.zAmp + innov * rng.normal();
      var a = Math.exp(-((start / fs) - this.prevStartS) / 50), s = Math.sqrt(Math.max(0, 1 - a * a));
      this.dRate = a * this.dRate + s * rng.normal();
      this.dAmp = a * this.dAmp + s * rng.normal();
    }
    this.first = false;
    this.prevStartS = start / fs;
    var rateDrift = p.rate_sd_bpm > 0 ? 1 + 0.5 * p.drift_amp_frac * I.clip(this.dRate, -2.5, 2.5) : 1;
    var ampDrift = p.vt_cv > 0 ? 1 + p.drift_amp_frac * I.clip(this.dAmp, -2.5, 2.5) : 1;
    var rate = I.clip(p.rate_bpm * rateDrift + p.rate_sd_bpm * this.zRate, p.rate_bpm / 4, 60 * fs / minimum);
    var period = Math.max(I.pyRound(minimum), I.pyRound(60 * fs / rate));
    var ti = Math.min(period - 2, Math.max(2, I.pyRound(period * duty))), te = period - ti;
    var holdStart = null, holdEnd = null, holdLen = Math.max(1, I.pyRound(p.hold_len * fs));
    if (this.pending.hold) {
      this.pending.hold = false;
      if (p.hold_phase === "peak") { holdStart = start + ti; holdEnd = holdStart + holdLen; this.holdW.push([holdStart / fs, holdEnd / fs]); }
      else { this.holdW.push([(start + ti + te) / fs, (start + ti + te + holdLen) / fs]); te += holdLen; }
    }
    var end = holdStart !== null ? holdEnd + te : start + ti + te;
    // Obstructive apnoeas start at a breath onset, from the button or a repeating schedule.
    if (p.obstructive_period_s > 0 && p.obstructive_duration_s > 0) { if (this.nextOcc === null) this.nextOcc = start / fs + 0.35 * p.obstructive_period_s; }
    else this.nextOcc = null;
    if (this.pending.obstruct || (this.nextOcc !== null && start / fs >= this.nextOcc)) {
      var occLen = I.pyRound(Math.max(p.obstructive_duration_s, 2) * fs);
      this.occ = [start, start + occLen]; this.occW.push([start / fs, (start + occLen) / fs]);
      if (this.nextOcc !== null && start / fs >= this.nextOcc) this.nextOcc = start / fs + p.obstructive_period_s;
      this.pending.obstruct = false;
    }
    var sigh = this.pending.sigh;
    this.pending.sigh = false;
    if (sigh && holdStart === null) { var extra = I.pyRound(p.post_sigh_pause_s * fs); te += extra; end += extra; }
    var base = p.peak_pmus_cmh2o !== null && p.peak_pmus_cmh2o !== undefined ? p.peak_pmus_cmh2o : I.calibratePeak(p.vt_l, 60 / p.rate_bpm, duty, p);
    this.basePmax = base;
    var recovery = this.prevSigh && !sigh ? p.post_sigh_scale : 1;
    var scale = ampDrift * Math.exp(-0.5 * sigma * sigma + sigma * this.zAmp) * (sigh ? p.sigh_scale : recovery);
    // Closed-loop CO2 chemoreflex (drive.py) when chemo_gain > 0.
    if (p.chemo_gain > 0 && this.n > 0) {
      var cDelay = p.chemo_delay_s !== undefined ? p.chemo_delay_s : 4.0;
      var cTau = p.chemo_tau_s !== undefined ? p.chemo_tau_s : 18.0;
      var qIdx = Math.max(0, Math.min(this.n - 1, Math.round(start - cDelay * fs)));
      var paDelayed = this.paco2.get(qIdx);
      var dtB = Math.max(0.5, period / fs);
      var aCh = cTau > 0 ? Math.exp(-dtB / Math.max(0.5, cTau)) : 0;
      this.sensedCo2 = aCh * this.sensedCo2 + (1 - aCh) * paDelayed;
      scale *= Math.exp(I.clip(p.chemo_gain * (this.sensedCo2 - (p.etco2_mmhg || 38.0)), -0.65, 1.0));
    } else {
      this.sensedCo2 = p.etco2_mmhg || 38.0;
    }
    if (p.periodic_cycle_s > 0) {
      var phi = (((start + 0.5 * period) / fs) % p.periodic_cycle_s) / p.periodic_cycle_s, active = Math.max(0.05, 1 - p.periodic_apnoea_frac);
      scale = phi >= active ? 0 : scale * 1.60 * Math.sin(Math.PI * phi / active);
    }
    var mid = start + Math.floor(ti / 2);
    if (this.occ && this.occ[0] <= mid && mid < this.occ[1]) { scale *= 1.15 + 0.85 * (mid - this.occ[0]) / Math.max(1, this.occ[1] - this.occ[0]); this.arousal = 2; }
    else if (this.arousal > 0) { scale *= this.arousal === 2 ? 1.65 : 1.30; this.arousal--; }
    var pmax = base * scale;
    this.prevSigh = sigh;
    if (sigh) this.sighW.push([start / fs, end / fs]);
    if (this.plan) this.finish = { pl: this.plan, e: start };
    this.plan = { start: start, ti: ti, te: te, end: end, holdStart: holdStart, holdEnd: holdEnd, pmax: pmax, sigh: sigh };
  };

  L.pmusAt = function (k) {
    var pl = this.plan;
    if (pl.holdStart !== null) return k < pl.holdStart ? pl.pmax * I.inspiratoryShape((k - pl.start) / pl.ti) : 0;
    return I.driveValue((k - pl.start) / this.fs, pl.ti / this.fs, pl.te / this.fs, pl.pmax, this.p.braking_tau_s);
  };

  L.clearAhead = function (ring, key, j) {
    for (var i = this[key] + 1; i <= j; i++) ring.set(i, 0);
    if (j > this[key]) this[key] = j;
  };

  L.beat = function (tb, k) {
    this.lastBeatT = tb;
    this.beats.push(tb);
    var p = this.p, fs = this.fs, vt = p.vt_l, i, vb = this.interpRing(this.vol, tb, k);
    var amp = 1 + p.qrs_mod_depth * (2 * (vb - this.volFloor) / vt - 1);
    var lo = Math.max(0, Math.ceil((tb - 0.27) * ECG_FS)), hi = Math.ceil((tb + 0.48) * ECG_FS);
    this.clearAhead(this.ecg, "ecgClear", hi - 1);
    for (i = lo; i < hi; i++) {
      var t = i / ECG_FS - tb, sum = 0;
      for (var m = 0; m < QRS.length; m++) sum += QRS[m][2] * (QRS[m][3] ? amp : 1) * I.gauss(t, QRS[m][0], QRS[m][1]);
      this.ecg.add(i, sum);
    }
    var mz = p.mayer_amp_bpm > 0 ? this.mayer(tb) : 0;
    var eb = I.clip(2 * (vb - this.volMid) / vt, -1.5, 1.5), ef = I.clip(this.interpRing(this.pmus, tb, k) / 7.5, 0, 3);
    var stiff = p.arterial_stiffness || 1.0, stiffScale = 1 / Math.sqrt(Math.max(0.25, stiff));
    var effPwa = (p.ppg_pwa_scale || 1.0) * stiffScale, basePtt = 0.20 * stiffScale;
    var dicLag = 0.22 * stiffScale, refAmp = I.clip(0.38 * (1 + 0.25 * (stiff - 1)), 0.20, 0.65);
    var sysW = I.clip(0.065 * (1 + 0.20 * (stiff - 1)), 0.045, 0.11);
    var areaScale = (0.065 + 0.38 * 0.10) / (sysW + refAmp * 0.10);
    var toneB = this.vascEng ? this.vascEng.tone : 0, resRatio = 1 + toneB;
    var ptt = (basePtt + 0.010 * ef - 0.006 * mz) / Math.sqrt(resRatio);
    var pa = I.clip(1 - effPwa * (0.020 * eb + 0.070 * ef) - 0.05 * (p.mayer_amp_bpm || 0) * mz, 0.30, 1.45) * areaScale / resRatio;
    this.pulses.push([1000 * ptt, pa]);
    var plo = Math.ceil((tb + 0.02) * fs), phi = Math.ceil((tb + 0.75) * fs);
    this.clearPulses(phi - 1);
    for (i = plo; i < phi; i++) {
      var tt = i / fs - tb;
      this.ppg.add(i, pa * (I.gauss(tt, ptt, sysW) + refAmp * I.gauss(tt, ptt + dicLag, 0.10)));
    }
    // Cardiogenic dip in thoracic impedance and the small ballistocardiographic head pulse in MEG.
    for (i = Math.ceil((tb + 0.02) * fs); i < Math.ceil((tb + 0.42) * fs); i++) this.imp.add(i, -0.08 * I.gauss(i / fs - tb, 0.14, 0.06));
    for (i = Math.ceil((tb + 0.05) * fs); i < Math.ceil((tb + 0.40) * fs); i++) {
      var gm = I.gauss(i / fs - tb, 0.16, 0.05);
      this.megAp.add(i, 0.015 * gm); this.megPitch.add(i, 0.010 * gm);
    }
  };

  // Sensors that receive heartbeat pulses ahead of the current sample share one clearing pointer.
  var PULSED = ["ppg", "imp", "megAp", "megPitch"];
  L.clearPulses = function (j) {
    for (var i = this.pulseClear + 1; i <= j; i++) for (var r = 0; r < PULSED.length; r++) this[PULSED[r]].set(i, 0);
    if (j > this.pulseClear) this.pulseClear = j;
  };

  // Summarise a finished breath (as _extract_mechanics_truth in phrenic).
  L.record = function (pl, e) {
    var fs = this.fs, k, start = pl.start;
    for (k = pl.start; k <= e; k++) if (this.flow.get(k) > 1e-6) { start = k; break; }
    var peak = -Infinity, pk = start, searchHi = pl.holdStart !== null ? Math.min(e, pl.holdStart + 1) : e;
    for (k = start; k <= searchHi; k++) { var f = this.flow.get(k); if (f > peak) { peak = f; pk = k; } }
    if (peak <= 1e-6) return;
    var inspEnd = e, expStart;
    if (pl.holdStart !== null) { inspEnd = pl.holdStart; expStart = Math.min(e, pl.holdEnd); }
    else { for (k = pk; k <= e; k++) if (this.flow.get(k) <= 0) { inspEnd = k; break; } expStart = inspEnd; }
    var pe = -Infinity, tp = 0, vt = 0;
    for (k = expStart; k <= e; k++) { var nf = -this.flow.get(k); if (nf > pe) { pe = nf; tp = k - expStart; } }
    for (k = start; k < inspEnd; k++) vt += 0.5 * (Math.max(this.flow.get(k), 0) + Math.max(this.flow.get(k + 1), 0)) / fs;
    var rcS = this.rc.slice(start, e + 1), abS = this.ab.slice(start, e + 1);
    this.breaths.push({
      lo: start, hi: e, start: start / fs, end: e / fs, duration: (e - start) / fs, vt: vt, sigh: pl.sigh,
      tptef: pe > 1e-6 ? tp / Math.max(1, e - expStart) : NaN, vee: this.vol.get(e),
      phase: I.phaseAngle(rcS, abS, 0, rcS.length), pmus: pl.pmax
    });
    if (this.breaths.length > 80) this.breaths.shift();
  };

  L.step = function () {
    var p = this.p, fs = this.fs, k = this.n, rng = this.rng;
    if (!this.plan || k >= this.plan.end) this.newPlan(this.plan ? this.plan.end : 0);
    if (this.pending.swallow) {
      this.pending.swallow = false;
      var sl = Math.max(1, I.pyRound(0.6 * fs));
      this.swallow = [k, k + sl]; this.swallowW.push([k / fs, (k + sl) / fs]);
    }
    if (this.pending.loose) {
      this.pending.loose = false;
      var ll = I.pyRound(3 * fs);
      this.loose = [k, k + ll, k > 0 ? this.belt.get(k - 1) : 0]; this.looseW.push([k / fs, (k + ll) / fs]);
    }
    if (this.pending.co2step) {
      this.pending.co2step = false;
      var cl2 = I.pyRound(15 * fs);
      this.co2Step = [k, k + cl2, 18.0]; this.co2W.push([k / fs, (k + cl2) / fs]);
    }
    var pl = this.plan, pm = this.pmusAt(k), swallowing = this.swallow && k >= this.swallow[0] && k < this.swallow[1];
    if (swallowing) pm = 0;
    var occluded = this.occ && k >= this.occ[0] && k < this.occ[1];
    var closed = (pl.holdStart !== null && k >= pl.holdStart && k < pl.holdEnd) || swallowing || occluded ? 1 : 0;
    var rampN = I.pyRound(0.06 * fs), g = 0;
    if (!closed) {
      if (k > 0 && this.closed.get(k - 1)) this.lastRelease = k;
      g = 1;
      if (rampN > 1 && this.lastRelease >= 0 && k - this.lastRelease < rampN) g = 0.5 * (1 - Math.cos(Math.PI * (k - this.lastRelease + 0.5) / rampN));
    }

    // One or two parallel lung units (sim.js lungUnits); total volume is shared out
    // again if the number of units changes while running.
    var units = I.lungUnits(p), j;
    if (!this.uv || this.uv.length !== units.length) {
      var tot = this.uv ? this.uv.reduce(function (a, b) { return a + b; }, 0) : 0;
      this.uv = units.map(function (u) { return u.share * tot; });
    }
    var v = 0, q = 0, qu = [];
    if (k > 0) {
      var g0 = this.g.get(k - 1), p0 = this.pmus.get(k - 1);
      for (j = 0; j < units.length; j++) this.uv[j] = I.stepUnit(units[j], this.uv[j], p0, pm, g0, g, fs);
    }
    for (j = 0; j < units.length; j++) {
      var qj = I.unitFlow(units[j], this.uv[j], pm, g, closed);
      qu.push(qj); v += this.uv[j]; q += qj;
    }
    this.qFast = units.length === 1 ? 0.5 * q : qu[0];
    this.qSlow = units.length === 1 ? 0.5 * q : qu[1];
    this.vFast = units.length === 1 ? 0.5 * v : this.uv[0];
    this.vSlow = units.length === 1 ? 0.5 * v : this.uv[1];
    this.vol.set(k, v); this.flow.set(k, q); this.pmus.set(k, pm); this.g.set(k, g); this.closed.set(k, closed);

    var rcf = p.rc_fraction, lag = p.rc_ab_lag_s;
    var paradox = closed && pm > 0;
    if (lag === 0 && !paradox && !this.u) this.u = 0;
    else if (k > 0) {
      // Konno-Mead lag, plus ribcage-abdomen opposition when breathing against a closed airway.
      var alpha = Math.exp(-(1 / fs) / (lag !== 0 ? Math.max(0.06, 0.5 * Math.abs(lag)) : 0.06));
      var target = rcf * (1 - rcf) * lag * 0.5 * (this.flow.get(k - 1) + q) - (paradox ? 0.020 * pm : 0);
      this.u = alpha * this.u + (1 - alpha) * target;
    }
    var rcv = rcf * v + this.u, abv = (1 - rcf) * v - this.u;
    this.rc.set(k, rcv); this.ab.set(k, abv);

    // Sensors
    var noise = p.noise_level, vt = p.vt_l, tk = k / fs;
    this.pres.set(k, Math.sign(q) * q * q + 0.1 + noise * Math.pow(vt * p.rate_bpm / (60 * p.duty_cycle), 2) * rng.normal());
    var aH = Math.exp(-2 * Math.PI * p.ac_highpass_hz / fs), x = abv / (1 - rcf), y = aH * x - aH * this.bx + aH * this.by;
    this.bx = x; this.by = y;
    var raw = y + noise * vt * rng.normal();
    this.beltSrc.set(k, x); this.beltRaw.set(k, raw);
    var cq = p.belt_clip_quantile;
    if (cq !== this.railQ || k >= this.nextRail) {
      this.railQ = cq; this.nextRail = k + fs;
      if (cq === null || cq === undefined) this.rail = null;
      else {
        var cnt = Math.min(k + 1, Math.round(60 * fs));
        this.rail = cnt >= 5 * fs ? I.quantile(this.beltRaw.slice(k + 1 - cnt, k + 1), cq) : null;
      }
    }
    var b = raw, cl = 0;
    if (this.rail !== null && raw >= this.rail) { b = this.rail; cl = 1; }
    if (this.loose && k >= this.loose[0] && k < this.loose[1]) { b = this.loose[2]; cl = 0; }
    this.belt.set(k, b); this.clipped.set(k, cl);

    var shots = Math.max(1, p.mri_shots_per_tr), shotDt = p.mri_tr_s / shots, scale = p.mri_pe_scale_mm_per_l * p.mri_polarity;
    while (this.nextShotT <= tk + 1e-12) {
      var vv = k === 0 ? v : this.vol.get(k - 1) + (v - this.vol.get(k - 1)) * (this.nextShotT - (k - 1) / fs) * fs;
      this.mri.push([this.nextShotT, vv * scale, this.shotInVol === 0 ? 1 : 0]);
      this.shotInVol = (this.shotInVol + 1) % shots;
      this.nextShotT += shotDt;
    }

    if (k >= this.nextMid) {
      this.nextMid = k + fs;
      var c2 = Math.min(k + 1, Math.round(30 * fs));
      var recent = this.vol.slice(k + 1 - c2, k + 1);
      this.volMid = S.median(recent);
      this.volFloor = I.quantile(recent, 0.05);
      this.rcMid = S.median(this.rc.slice(k + 1 - c2, k + 1));
    }
    this.clearPulses(k);
    var mzk = p.mayer_amp_bpm > 0 ? this.mayer(tk) : 0;
    this.ppg.add(k, -0.08 * I.clip(2 * (v - this.volMid) / vt, -1.5, 1.5) + noise * rng.normal());

    // Causal two-pool CO2 + cortical BOLD + alveolar O2/SpO2 + vascular/baroreflex loop.
    var pInsp = (this.co2Step && k >= this.co2Step[0] && k < this.co2Step[1]) ? this.co2Step[2] : 0;
    var gRes = this.gasEng.step(q, p.dead_space_l, pInsp, p.metabolic_scale || 1.0, rng, noise);
    this.paco2.set(k, gRes.paco2); this.boldSig.set(k, gRes.bold);
    this.pao2.set(k, gRes.pao2); this.spo2True.set(k, gRes.spo2True); this.spo2.set(k, gRes.spo2Pct);
    var expNow = 2 * (v - this.volFloor) / Math.max(1e-6, vt) - 1;
    var intrHrNow = p.heart_rate_bpm + p.rsa_amp_bpm * I.clip(expNow, -1, 1) + p.mayer_amp_bpm * mzk;
    var vRes = this.vascEng.step(p, gRes.paco2, mzk, expNow, intrHrNow);
    this.bpMap.set(k, vRes.map); this.bpSbp.set(k, vRes.sbp); this.bpDbp.set(k, vRes.dbp);
    this.vascTone.set(k, vRes.tone); this.hrBaro.set(k, vRes.hrChange);
    var rrEst = 60 / Math.max(25, (this.prevHr * 60) || p.heart_rate_bpm);
    var bPhase = this.lastBeatT > -5 ? I.clip((tk - this.lastBeatT) / rrEst, 0, 0.999) : 0;
    this.bp.set(k, vRes.dbp + (vRes.sbp - vRes.dbp) * I.arterialPulse(bPhase) + (noise > 0 ? 10 * noise * rng.normal() : 0));

    // Capnography: branched dead-space tree, rebuilt (keeping its gas) if its settings change.
    var het = p.ventilation_heterogeneity || 0, ck = p.dead_space_l + "|" + het;
    if (ck !== this.capKey) {
      var old = this.capEng;
      this.capEng = new I.Capno(p.dead_space_l, het, fs);
      if (old) ["trach", "bf", "bs", "y", "cum"].forEach(function (f) { this.capEng[f] = old[f]; }, this);
      this.capKey = ck;
    }
    this.capMix.set(k, this.capEng.step(this.qFast, this.qSlow, gRes.paco2, pInsp));
    var shift = Math.max(0, I.pyRound(p.capno_delay_s * fs));
    this.capno.set(k, Math.max(0, (k >= shift ? this.capMix.get(k - shift) : 0) + (noise > 0 ? noise * 0.4 * 38 * rng.normal() : 0)));
    // Thermistor: first-order thermal lag of airflow.
    var aT = p.thermistor_tau_s > 0 ? Math.exp(-(1 / fs) / p.thermistor_tau_s) : 0;
    this.thermY = (1 - aT) * q + aT * this.thermY;
    var bM = Math.exp(-(1 / fs) / 30);
    this.flowMs = bM * this.flowMs + (1 - bM) * q * q;
    this.therm.set(k, this.thermY + (noise > 0 ? noise * Math.max(0.2, Math.sqrt(this.flowMs)) * rng.normal() : 0));
    // Thoracic impedance follows the ribcage band; MEG coils follow lung volume.
    this.imp.add(k, 1.4 * (rcv - this.rcMid) + (noise > 0 ? noise * 0.5 * rng.normal() : 0));
    var vr = v - this.volMid, aP = Math.exp(-(1 / fs) / 0.06);
    this.pitchY = (1 - aP) * vr + aP * this.pitchY;
    var apv = 0.22 * vr, piv = 0.14 * this.pitchY;
    if (noise > 0) {
      var aD = Math.exp(-(1 / fs) / 30), cD = Math.sqrt(1 - aD * aD), ds = Math.min(1, noise / 0.01);
      this.driftAp = cD * rng.normal() + aD * this.driftAp;
      this.driftPi = cD * rng.normal() + aD * this.driftPi;
      apv += 0.025 * ds * this.driftAp + noise * 0.15 * rng.normal();
      piv += 0.018 * ds * this.driftPi + noise * 0.10 * rng.normal();
    }
    this.megAp.add(k, apv); this.megPitch.add(k, piv);

    while (this.ecgN / ECG_FS <= tk + 1e-12) {
      var e = this.ecgN, tau = e / ECG_FS, expn = 2 * (this.interpRing(this.vol, tau, k) - this.volFloor) / vt - 1;
      var mz = p.mayer_amp_bpm > 0 ? this.mayer(tau) : 0;
      var hr = Math.max(25, p.heart_rate_bpm + p.rsa_amp_bpm * I.clip(expn, -1, 1) + p.mayer_amp_bpm * mz + vRes.hrChange) / 60;
      var prevC = this.cycles;
      if (e > 0) this.cycles += 0.5 * (this.prevHr + hr) / ECG_FS;
      this.prevHr = hr;
      if (this.ecgClear < e) { this.ecg.set(e, 0); this.ecgClear = e; }
      this.ecg.add(e, noise * rng.normal());
      while (e > 0 && this.cycles >= this.nextHalf) {
        this.beat((e - 1 + (this.nextHalf - prevC) / (this.cycles - prevC)) / ECG_FS, k);
        this.nextHalf += 1;
      }
      this.ecgN++;
    }

    if (this.finish && k >= this.finish.e) { this.record(this.finish.pl, this.finish.e); this.finish = null; }
    if (k % 1000 === 0) this.trim(tk);
    this.n = k + 1;
  };

  L.trim = function (tk) {
    var old = tk - KEEP_S + 5;
    while (this.mri.length && this.mri[0][0] < old) this.mri.shift();
    while (this.beats.length && this.beats[0] < old) { this.beats.shift(); this.pulses.shift(); }
    ["sighW", "holdW", "swallowW", "looseW", "occW", "co2W"].forEach(function (key) { this[key] = this[key].filter(function (w) { return w[1] >= old; }); }, this);
  };

  // A plain-array view of the last dur seconds, ending lag seconds before the newest sample.
  L.window = function (dur, lag) {
    var self = this, p = this.p, fs = this.fs, tEnd = this.time() - lag, ws = tEnd - dur;
    var iEnd = Math.max(0, Math.floor(tEnd * fs)), iStart = Math.max(0, Math.ceil(ws * fs), iEnd - this.cap + 2);
    if (iEnd < iStart) iEnd = iStart;
    var n = iEnd - iStart + 1, time = new Float64Array(n), i;
    for (i = 0; i < n; i++) time[i] = (iStart + i) / fs - ws;
    function sl(r, T) { return r.slice(iStart, iEnd + 1, T); }
    var e0 = Math.max(0, Math.ceil(ws * ECG_FS)), e1 = Math.max(e0, Math.floor(tEnd * ECG_FS)), ecgTime = new Float64Array(e1 - e0 + 1);
    for (i = 0; i < ecgTime.length; i++) ecgTime[i] = (e0 + i) / ECG_FS - ws;
    var subT = [], subV = [], volT = [], volV = [];
    this.mri.forEach(function (m) {
      if (m[0] >= ws && m[0] <= tEnd) { subT.push(m[0] - ws); subV.push(m[1]); if (m[2]) { volT.push(m[0] - ws); volV.push(m[1]); } }
    });
    var volume = sl(this.vol), scale = p.mri_pe_scale_mm_per_l * p.mri_polarity, pe = new Float64Array(n);
    for (i = 0; i < n; i++) pe[i] = volume[i] * scale;
    // Sample causal two-pool PaCO2-driven BOLD directly onto the MRI volume clock.
    var bold = new Float64Array(volT.length);
    for (i = 0; i < volT.length; i++) {
      bold[i] = this.interpRing(this.boldSig, ws + volT[i], iEnd);
    }
    function inView(list) {
      return list.filter(function (w) { return w[1] > ws && w[0] < tEnd; })
        .map(function (w) { return [Math.max(0, w[0] - ws), Math.min(dur, w[1] - ws)]; });
    }
    // Per-beat pulse transit time (ms) and pulse amplitude, aligned with beats.
    var beatsIn = [], pttIn = [], paIn = [];
    for (i = 0; i < this.beats.length; i++) {
      var tb = this.beats[i];
      if (tb >= ws - 2 && tb <= tEnd) { beatsIn.push(tb - ws); pttIn.push(this.pulses[i][0]); paIn.push(this.pulses[i][1]); }
    }
    return {
      live: true, params: Object.assign({}, p, { duration_s: dur }), labelOffset: ws, fs: fs, n: n, time: time,
      flow: sl(this.flow), volume: volume, pmus: sl(this.pmus), rc: sl(this.rc), ab: sl(this.ab), beltSource: sl(this.beltSrc),
      pressure: sl(this.pres), belt: sl(this.belt), clipped: sl(this.clipped, Uint8Array), rail: this.rail, ppg: sl(this.ppg),
      capno: sl(this.capno), therm: sl(this.therm), imped: sl(this.imp), megAp: sl(this.megAp), megPitch: sl(this.megPitch), bold: bold,
      paco2: sl(this.paco2), boldSig: sl(this.boldSig), pao2: sl(this.pao2), spo2: sl(this.spo2), spo2True: sl(this.spo2True),
      bp: sl(this.bp), bpSbp: sl(this.bpSbp), bpDbp: sl(this.bpDbp), bpMap: sl(this.bpMap),
      vascularTone: sl(this.vascTone), hrBaro: sl(this.hrBaro),
      beats: beatsIn, pulseTransit: pttIn, pulseAmp: paIn,
      ecgTime: ecgTime, ecg: this.ecg.slice(e0, e1 + 1), pe: pe,
      mriSubTime: Float64Array.from(subT), mriSub: Float64Array.from(subV), mriVolTime: Float64Array.from(volT), mriVol: Float64Array.from(volV),
      sighWindows: inView(this.sighW), obstructiveWindows: inView(this.occW), holdWindows: inView(this.holdW), swallowWindows: inView(this.swallowW), looseWindows: inView(this.looseW), co2Windows: inView(this.co2W),
      breaths: this.breaths.filter(function (b) { return b.lo >= iStart && b.hi <= iEnd; })
        .map(function (b) { return Object.assign({}, b, { lo: b.lo - iStart, hi: b.hi - iStart }); }),
      basePmax: this.basePmax
    };
  };

  L.anatomyFrame = function () {
    if (this.n <= 0) return null;
    var k = this.n - 1, p = this.p, t = k / this.fs;
    var vol = this.vol.get(k), pmus = this.pmus.get(k), flow = this.flow.get(k);
    var dtb = t - this.lastBeatT;
    var beatFlash = (dtb >= 0 && dtb < 0.28) ? Math.exp(-Math.pow((dtb - 0.05) / 0.065, 2)) : 0;
    return {
      t: t, flow: flow, vol: vol, vFast: this.vFast, vSlow: this.vSlow,
      rc: this.rc.get(k), ab: this.ab.get(k), pmus: pmus,
      alv: vol / Math.max(0.02, p.compliance_l_cmh2o) - pmus,
      closed: !!this.closed.get(k), clipped: !!this.clipped.get(k),
      co2: this.capMix.get(k), beatFlash: beatFlash,
      hr: this.prevHr * 60 || p.heart_rate_bpm,
      het: p.ventilation_heterogeneity || 0, vMid: this.volMid, vt: p.vt_l, rcFrac: p.rc_fraction
    };
  };

  L.summary = function () {
    // The last four ordinary breaths, so the numbers follow a settings change within a few breaths.
    var normal = this.breaths.filter(function (b) { return !b.sigh; }).slice(-4);
    function med(key) { return S.median(normal.map(function (b) { return b[key]; }).filter(function (v) { return v !== null && isFinite(v); })); }
    return { rate: S.median(normal.map(function (b) { return 60 / b.duration; })), vt: med("vt"), tptef: med("tptef"), vee: med("vee"), phase: med("phase"), pmus: med("pmus") };
  };

  if (typeof module !== "undefined" && module.exports) module.exports = LiveStream;
  else root.BreathLive = LiveStream;
})(typeof globalThis !== "undefined" ? globalThis : this);

