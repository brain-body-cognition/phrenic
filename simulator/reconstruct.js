// Reconstruct view: cross-sensor array completion with 90% credible bands,
// demographic lifespan priors (SL-1277 / phrenic.replay), and two-sensor rescue.
(function () {
  "use strict";

  var TH = window.PhrenicTheme, INK = TH.ink, MUTED = TH.muted, ALT = TH.alt[0];
  // Semantic colour per channel, matching the other workspaces.
  var R_TONE = { belt: "belt", chest: "belt", flow: "air", capno: "co2", bold: "co2", dhr: "heart", ecg_in: "heart", ppg: "heart", mri_b0: null };
  function rToneColour(id) { return TH.on(R_TONE[id]); }
  var LINE = "#d8dde4", GRID = "#e9edf2";
  var SANS = '"IBM Plex Sans", Helvetica, Arial, sans-serif';
  var N_DRAWS = 48;
  var PB_DRY = 713.0, BETA_CO2 = 0.0055;
  var RSA_BETA = [0.1510, -0.8302, 0.4599, -0.7955, 0.2163];
  var PWA_BETA = [1.0437, 0.4075, 0.6691, -1.9728, 0.0613];

  function $(id) { return document.getElementById(id); }
  function clamp(v, lo, hi) { return v < lo ? lo : v > hi ? hi : v; }
  function fix(v, d) { return Number(v).toFixed(d); }

  // Deterministic PRNG (Mulberry32) + Box-Muller for common random numbers across redraws.
  function mulberry32(seed) {
    var a = seed >>> 0;
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      var t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function makeGaussian(rng) {
    var spare = null;
    return function () {
      if (spare !== null) { var s = spare; spare = null; return s; }
      var u = 0, v = 0;
      while (u <= 1e-12) u = rng();
      while (v <= 1e-12) v = rng();
      var r = Math.sqrt(-2 * Math.log(u)), th = 2 * Math.PI * v;
      spare = r * Math.sin(th);
      return r * Math.cos(th);
    };
  }

  function zscore(a) {
    var n = a.length, sum = 0, sq = 0, i;
    for (i = 0; i < n; i++) sum += a[i];
    var m = sum / n;
    for (i = 0; i < n; i++) { var d = a[i] - m; sq += d * d; }
    var sd = Math.sqrt(sq / n);
    if (sd < 1e-9) sd = 1;
    var out = new Float64Array(n);
    for (i = 0; i < n; i++) out[i] = (a[i] - m) / sd;
    return out;
  }

  function percentile(sorted, p) {
    var n = sorted.length;
    if (!n) return 0;
    var idx = (p / 100) * (n - 1), lo = Math.floor(idx), hi = Math.ceil(idx);
    if (lo === hi) return sorted[lo];
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (idx - lo);
  }

  function arrPercentile(a, p) {
    var s = Float64Array.from(a);
    s.sort();
    return percentile(s, p);
  }

  function arrP5P95(a) {
    var s = Float64Array.from(a);
    s.sort();
    return [percentile(s, 5), percentile(s, 95)];
  }

  function medianVal(a) { return arrPercentile(a, 50); }

  function gradient(a, dt) {
    var n = a.length, out = new Float64Array(n);
    if (n < 2) return out;
    out[0] = (a[1] - a[0]) / dt;
    out[n - 1] = (a[n - 1] - a[n - 2]) / dt;
    for (var i = 1; i < n - 1; i++) out[i] = (a[i + 1] - a[i - 1]) / (2 * dt);
    return out;
  }

  function shiftInterp(a, lagS, fs) {
    var n = a.length, out = new Float64Array(n), sh = lagS * fs;
    for (var i = 0; i < n; i++) {
      var u = clamp(i - sh, 0, n - 1), lo = Math.floor(u), hi = Math.min(n - 1, lo + 1);
      out[i] = a[lo] + (a[hi] - a[lo]) * (u - lo);
    }
    return out;
  }

  // Smooth band-limited noise (sum of respiratory-band sinusoids, fast and zero-phase).
  function makeSmoothNoise(n, fs, rng, fLo, fHi) {
    var out = new Float64Array(n), K = 14, i, k;
    for (k = 0; k < K; k++) {
      var f = fLo + (fHi - fLo) * rng();
      var ph = 2 * Math.PI * rng();
      var amp = 0.6 + 0.8 * rng();
      var w = 2 * Math.PI * f / fs;
      for (i = 0; i < n; i++) out[i] += amp * Math.sin(w * i + ph);
    }
    return zscore(out);
  }

  // Precompute common random numbers for N_DRAWS so dragging sliders never flickers.
  var DRAW_POOL = null;
  function getDrawPool(n, fs) {
    if (DRAW_POOL && DRAW_POOL.n === n) return DRAW_POOL;
    var rng = mulberry32(20261204), randn = makeGaussian(rng);
    var draws = [];
    for (var d = 0; d < N_DRAWS; d++) {
      draws.push({
        zVt: randn(),
        zDead: randn(),
        zEtco2: randn(),
        zRcFrac: randn(),
        zRcLag: randn(),
        zWrc: randn(),
        zLag: randn(),
        zLagEcg: randn(),
        zMriGain: randn(),
        zCvr: randn(),
        zRsa: randn(),
        zPwa: randn(),
        zClipArch: randn(),
        mayerF: 0.08 + 0.04 * rng(),
        mayerAmp: 0.55 + 1.60 * rng(),
        mayerPh: 2 * Math.PI * rng(),
        ppgNoiseAmp: 0.65 + 1.85 * rng(),
        respNoise: makeSmoothNoise(n, fs, rng, 0.07, 0.55),
        rcNoise: makeSmoothNoise(n, fs, rng, 0.08, 0.50),
        ppgNoise: makeSmoothNoise(n, fs, rng, 0.06, 0.45)
      });
    }
    DRAW_POOL = { n: n, draws: draws };
    return DRAW_POOL;
  }

  // Exact demographic priors from phrenic.replay._demographic_priors (SL-1277).
  function demographicPriors(useDemo, demo) {
    if (!useDemo) {
      return {
        vtMed: 0.48, vtLogSd: 0.28,
        deadMed: 0.15, deadSd: 0.025,
        rsaLogMu: Math.log(2.0), rsaLogSd: 0.65,
        pwaLogMu: Math.log(3.4), pwaLogSd: 0.55
      };
    }
    var age = clamp(demo.age, 6, 85);
    var fem = demo.sex === "F" ? 1.0 : 0.0;
    var ht = clamp(demo.height_cm, 120, 215);
    var bmi = clamp(demo.bmi, 15, 50);
    var baseKg = fem >= 0.5 ? 45.5 : 50.0;
    var pbw = Math.max(18.0, baseKg + 0.91 * (ht - 152.4));
    var vtMed = clamp(0.007 * pbw, 0.16, 0.85);
    var deadMed = clamp(0.0022 * pbw, 0.05, 0.24);
    var a = (Math.min(age, 85.0) - 40.0) / 50.0;
    var a2 = a * a, a3 = a2 * a, dBmi = (bmi - 25.0) / 5.0;
    var rsaLogMu = RSA_BETA[0] + RSA_BETA[1] * a + RSA_BETA[2] * a2 + RSA_BETA[3] * a3 + RSA_BETA[4] * fem + 0.050 * dBmi;
    var pwaLogMu = PWA_BETA[0] + PWA_BETA[1] * a + PWA_BETA[2] * a2 + PWA_BETA[3] * a3 + PWA_BETA[4] * fem + 0.070 * dBmi;
    return {
      vtMed: vtMed, vtLogSd: 0.18,
      deadMed: deadMed, deadSd: 0.018,
      rsaLogMu: rsaLogMu, rsaLogSd: 0.55,
      pwaLogMu: pwaLogMu, pwaLogSd: 0.49
    };
  }

  // Fast capnogram from flow (dead-space washout + 0.20 s mixing tau).
  function capnogramFromFlow(flow, fs, deadL, etco2) {
    var n = flow.length, dt = 1 / fs, out = new Float64Array(n);
    var vExp = 0, y = 0, aMix = Math.exp(-dt / 0.20), target;
    for (var i = 0; i < n; i++) {
      var q = flow[i];
      if (q < 0) {
        vExp += -q * dt;
        var frac = clamp((vExp - deadL * 0.75) / Math.max(0.04, deadL * 0.55), 0, 1);
        target = etco2 * (frac * (0.86 + 0.14 * clamp(vExp / 0.5, 0, 1)));
      } else {
        vExp = 0;
        target = 0;
      }
      y = aMix * y + (1 - aMix) * target;
      out[i] = y;
    }
    return out;
  }

  // Exact two-pool CO2 + delayed cortical BOLD from phrenic.gas.simulate_two_pool_co2.
  function twoPoolBold(flow, fs, deadL, etco2, cvr) {
    var n = flow.length, dt = 1 / fs;
    var qFresh = new Float64Array(n), vInh = 0, inInsp = false, sumQf = 0, i;
    for (i = 0; i < n; i++) {
      var qi = flow[i];
      if (qi > 0) {
        if (!inInsp) { vInh = 0; inInsp = true; }
        var vNext = vInh + qi * dt;
        if (vNext > deadL) {
          var qf = (vNext - Math.max(vInh, deadL)) / dt;
          qFresh[i] = qf; sumQf += qf;
        }
        vInh = vNext;
      } else inInsp = false;
    }
    var gBlood = (5.0 / 60.0) * BETA_CO2;
    var paInit = etco2 + 2.0;
    var vco2 = Math.max(1e-4, sumQf / n) * (paInit / PB_DRY);
    var pa = paInit, pv = pa + vco2 / gBlood;
    var invVa = PB_DRY / 2.8, invVs = 1 / (18.0 * BETA_CO2);
    var sub = 5, h = dt / sub, paArr = new Float64Array(n);
    for (i = 0; i < n; i++) {
      paArr[i] = pa;
      var qfi = qFresh[i];
      for (var s = 0; s < sub; s++) {
        var flux = gBlood * (pv - pa);
        pa = Math.max(10, pa + h * invVa * (flux - qfi * (pa / PB_DRY)));
        pv = Math.max(15, pv + h * invVs * (vco2 - flux));
      }
    }
    // 1.5 s arterial smoothing.
    var aArt = Math.exp(-dt / 1.5), paco2 = new Float64Array(n), cur = 0;
    for (i = 0; i < n; i++) {
      cur = aArt * cur + (1 - aArt) * (paArr[i] - paArr[0]);
      paco2[i] = cur + paArr[0];
    }
    var med = medianVal(paco2), shift = Math.round(5.0 * fs);
    var aB = Math.exp(-dt / 3.5), b1 = 0, b2 = 0, bold = new Float64Array(n);
    for (i = 0; i < n; i++) {
      var dCo2 = i >= shift ? paco2[i - shift] - med : 0;
      b1 = aB * b1 + (1 - aB) * dCo2;
      b2 = aB * b2 + (1 - aB) * b1;
      bold[i] = cvr * b2;
    }
    return bold;
  }

  // Smooth positive half-sine arches over contiguous clipped runs (models unknown peak above rail).
  function clippedArches(clipped) {
    var n = clipped.length, arch = new Float64Array(n), i = 0;
    while (i < n) {
      if (!clipped[i]) { i++; continue; }
      var j = i;
      while (j < n && clipped[j]) j++;
      var len = j - i;
      for (var k = 0; k < len; k++) {
        var u = (k + 0.5) / len;
        arch[i + k] = Math.sin(Math.PI * u) * Math.min(1.35, 0.55 + len / 18);
      }
      i = j;
    }
    return arch;
  }

  // Generate a live synthetic person driven directly by Age, Sex, Height, BMI.
  function makeSyntheticRecording(demo, fs, durS) {
    var n = Math.round(fs * durS), dt = 1 / fs;
    var pri = demographicPriors(true, demo);
    var age = clamp(demo.age, 6, 85);
    // Lifespan resting pace: ~21 bpm in childhood, ~15 bpm in young adults, ~13.5 bpm older.
    var rateBpm = 13.4 + 7.6 * Math.exp(-(age - 6) / 14);
    var periodBase = 60 / rateBpm;
    var rng = mulberry32(90210), randn = makeGaussian(rng);
    var vol = new Float64Array(n), t = 0, idx = 0;
    // Build breaths with mild AR(1) variability, 45 s slow depth wave, and one sigh near 26 s.
    var prevDt = 0, sighDone = false;
    while (t < durS + 2) {
      var isSigh = !sighDone && t >= 23.5;
      if (isSigh) sighDone = true;
      var dP = 0.35 * prevDt + 0.08 * periodBase * randn();
      prevDt = dP;
      var T = clamp(periodBase + dP, 1.8, 7.0) * (isSigh ? 1.25 : 1.0);
      var duty = 0.40;
      var slow = 1 + 0.10 * Math.sin(2 * Math.PI * t / 42 + 0.4);
      var amp = pri.vtMed * slow * (isSigh ? 1.68 : (1 + 0.07 * randn()));
      var tEnd = t + T;
      while (idx < n && idx * dt < tEnd) {
        var u = (idx * dt - t) / T;
        var shape = u < duty
          ? 0.5 * (1 - Math.cos(Math.PI * u / duty))
          : 0.5 * (1 + Math.cos(Math.PI * Math.pow((u - duty) / (1 - duty), 0.85)));
        vol[idx] = amp * shape;
        idx++;
      }
      t = tEnd;
    }
    var flow = gradient(vol, dt);
    var rcRaw = new Float64Array(n), abRaw = new Float64Array(n);
    var vShift = shiftInterp(vol, -0.14, fs);
    for (var i = 0; i < n; i++) {
      rcRaw[i] = 0.42 * vShift[i];
      abRaw[i] = 0.58 * vol[i];
    }
    var beltZ = zscore(abRaw), chestZ = zscore(rcRaw);
    var rail = arrPercentile(beltZ, 74);
    var bClip = new Float64Array(n), clipped = new Uint8Array(n);
    for (i = 0; i < n; i++) {
      if (beltZ[i] >= rail - 1e-6) { bClip[i] = rail; clipped[i] = 1; }
      else bClip[i] = beltZ[i];
    }
    var vZ = zscore(vol);
    var rsaTrue = Math.exp(pri.rsaLogMu);
    var pwaTrue = Math.exp(pri.pwaLogMu);
    var edrNoise = makeSmoothNoise(n, fs, rng, 0.08, 0.55);
    var ppgNoise = makeSmoothNoise(n, fs, rng, 0.06, 0.40);
    var ecgWaveZ = new Float64Array(n), dhr = new Float64Array(n), ppg = new Float64Array(n), mriB0 = new Float64Array(n);
    var vMed = medianVal(vol);
    for (i = 0; i < n; i++) {
      var ti = i * dt;
      ecgWaveZ[i] = 0.86 * vZ[i] + 0.36 * edrNoise[i];
      dhr[i] = (rsaTrue / Math.SQRT2) * vZ[i] + 1.15 * Math.sin(2 * Math.PI * 0.098 * ti + 1.1);
      ppg[i] = -pwaTrue * vZ[i] + 1.2 * ppgNoise[i];
      mriB0[i] = 1.25 * (vol[i] - vMed) + 0.03 * randn();
    }
    ecgWaveZ = zscore(ecgWaveZ);
    var capno = capnogramFromFlow(flow, fs, pri.deadMed, 38.2);
    var bold = twoPoolBold(flow, fs, pri.deadMed, 38.2, 0.46);
    return {
      label: "Synthetic person (full multi-sensor array)",
      source_note: "Generated live from the lifespan model: every sensor shares one synthetic participant with a sigh near 25 s.",
      real: false,
      demo: { age: demo.age, sex: demo.sex, height_cm: demo.height_cm, bmi: demo.bmi, height_estimated: false },
      available: ["belt", "clipped_belt", "dual_rip", "ecg", "mri_b0", "airflow"],
      default_obs: ["clipped_belt", "mri_b0"],
      held_out: ["belt", "flow", "dhr", "capno", "ppg", "bold", "chest_z", "mri_b0"],
      morph_rsa_r: 0.85,
      clip_rail: rail,
      signals: {
        belt_z: beltZ,
        belt_clip_z: bClip,
        clipped: clipped,
        chest_z: chestZ,
        ecg_wave_z: ecgWaveZ,
        mri_b0_mm: mriB0,
        flow_l_s: flow,
        volume_l: vol,
        dhr_bpm: dhr,
        capno_mmhg: capno,
        ppg_pct: ppg,
        bold_co2_pct: bold
      }
    };
  }

  function envelope(draws, n) {
    var med = new Float64Array(n), p05 = new Float64Array(n), p95 = new Float64Array(n);
    var buf = new Float64Array(draws.length), m = draws.length, i, d;
    for (i = 0; i < n; i++) {
      for (d = 0; d < m; d++) buf[d] = draws[d][i];
      buf.sort();
      p05[i] = percentile(buf, 5);
      med[i] = percentile(buf, 50);
      p95[i] = percentile(buf, 95);
    }
    return { median: med, p05: p05, p95: p95 };
  }

  function scoreAgainst(obs, env) {
    var n = obs.length, inside = 0, wSum = 0, mx = 0, my = 0, i;
    for (i = 0; i < n; i++) {
      if (obs[i] >= env.p05[i] && obs[i] <= env.p95[i]) inside++;
      wSum += env.p95[i] - env.p05[i];
      mx += obs[i]; my += env.median[i];
    }
    mx /= n; my /= n;
    var num = 0, dx = 0, dy = 0;
    for (i = 0; i < n; i++) {
      var a = obs[i] - mx, b = env.median[i] - my;
      num += a * b; dx += a * a; dy += b * b;
    }
    var r = dx > 1e-12 && dy > 1e-12 ? num / Math.sqrt(dx * dy) : 0;
    return { cov: 100 * inside / n, width: wSum / n, r: r };
  }

  // Core reconstruction engine: fuses selected observed sensors and projects all channels.
  function runReconstruction(rec, obsSet, useDemo, demo, fs) {
    var sig = rec.signals, n = sig.belt_z.length, dt = 1 / fs;
    var pri = demographicPriors(useDemo, demo);
    var pool = getDrawPool(n, fs).draws;
    var hasAirflow = !!obsSet.airflow && !!sig.flow_l_s;
    var hasDual = !!obsSet.dual_rip && !!sig.chest_z;
    var hasBelt = !!obsSet.belt;
    var hasClip = !!obsSet.clipped_belt;
    var hasEcg = !!obsSet.ecg && !!sig.ecg_wave_z;
    var hasB0 = !!obsSet.mri_b0 && !!sig.mri_b0_mm;
    var b0Z = hasB0 ? zscore(sig.mri_b0_mm) : null;
    var arches = hasClip ? clippedArches(sig.clipped) : null;
    var sigR = clamp(Math.abs(rec.morph_rsa_r || 0.72), 0.25, 0.92);
    var ecgSd = Math.sqrt(Math.max(0.18, 1 - sigR * sigR));

    var beltD = [], chestD = [], flowD = [], capnoD = [], dhrD = [], ppgD = [], boldD = [], b0D = [];
    for (var d = 0; d < N_DRAWS; d++) {
      var p = pool[d];
      var vtL = clamp(pri.vtMed * Math.exp(pri.vtLogSd * p.zVt), 0.14, 1.25);
      var deadL = clamp(pri.deadMed + pri.deadSd * p.zDead, 0.05, 0.26);
      var etco2 = clamp(38.0 + 3.2 * p.zEtco2, 30, 48);
      var rcFrac = clamp(0.40 + 0.14 * p.zRcFrac, 0.15, 0.78);
      var rcLag = clamp(-0.14 + 0.14 * p.zRcLag, -0.45, 0.25);
      var mriGain = 1.2 * Math.exp(0.28 * p.zMriGain);
      var cvr = clamp(0.45 * Math.exp(0.30 * p.zCvr), 0.15, 1.40);
      var rsaAmp = clamp(Math.exp(pri.rsaLogMu + pri.rsaLogSd * p.zRsa), 0.15, 14.0);
      var pwaPct = clamp(Math.exp(pri.pwaLogMu + pri.pwaLogSd * p.zPwa), 0.4, 15.0);

      var vDraw, qDraw, beltOut, chestOut;
      if (hasAirflow) {
        qDraw = Float64Array.from(sig.flow_l_s);
        vDraw = Float64Array.from(sig.volume_l);
        var vSh = shiftInterp(vDraw, rcLag, fs);
        var rcTmp = new Float64Array(n), abTmp = new Float64Array(n);
        for (var i = 0; i < n; i++) {
          rcTmp[i] = rcFrac * vSh[i];
          abTmp[i] = (1 - rcFrac) * vDraw[i];
        }
        var rcZ = zscore(rcTmp), abZ = zscore(abTmp);
        chestOut = new Float64Array(n); beltOut = new Float64Array(n);
        for (i = 0; i < n; i++) {
          chestOut[i] = rcZ[i] + 0.20 * p.rcNoise[i];
          beltOut[i] = abZ[i] + 0.20 * p.respNoise[i];
        }
      } else {
        // Fuse all active normalised sensors via pointwise inverse-variance weighting.
        var latZ = new Float64Array(n);
        var lagBelt = 0.12 * p.zLag, lagEcg = 0.15 + 0.26 * p.zLagEcg;
        var bCleanSh = hasBelt ? shiftInterp(sig.belt_z, lagBelt, fs) : null;
        var bClipSh = hasClip ? shiftInterp(sig.belt_clip_z, lagBelt * 0.5, fs) : null;
        var cSh = hasDual ? shiftInterp(sig.chest_z, lagBelt * 0.4, fs) : null;
        var aSh = hasDual ? shiftInterp(sig.belt_z, lagBelt * 0.4, fs) : null;
        var ecgSh = hasEcg ? shiftInterp(sig.ecg_wave_z, lagEcg, fs) : null;
        var b0Sh = hasB0 ? shiftInterp(b0Z, 0.06 * p.zLag, fs) : null;
        var wRc = clamp(0.45 + 0.10 * p.zWrc, 0.22, 0.72);
        var archScale = Math.exp(Math.log(0.95) + 0.48 * p.zClipArch);

        for (i = 0; i < n; i++) {
          var wSum = 0, valSum = 0, isClippedHere = hasClip && sig.clipped[i];
          if (hasDual) {
            var wD = 1 / (0.16 * 0.16);
            valSum += wD * (wRc * cSh[i] + (1 - wRc) * aSh[i]);
            wSum += wD;
          } else if (hasBelt) {
            var wB = 1 / (0.22 * 0.22);
            valSum += wB * bCleanSh[i];
            wSum += wB;
          } else if (hasClip && !isClippedHere) {
            var wC = 1 / (0.22 * 0.22);
            valSum += wC * bClipSh[i];
            wSum += wC;
          }
          if (hasEcg) {
            var wE = 1 / (ecgSd * ecgSd);
            valSum += wE * (sigR * ecgSh[i]);
            wSum += wE;
          }
          if (hasB0) {
            var wM = 1 / (0.16 * 0.16);
            valSum += wM * b0Sh[i];
            wSum += wM;
          }
          if (wSum > 0) {
            var postSd = 1 / Math.sqrt(wSum);
            latZ[i] = valSum / wSum + postSd * p.respNoise[i];
            if (isClippedHere && latZ[i] < sig.belt_clip_z[i] - 0.15) {
              // Clipped rail still gives a lower-bound floor.
              latZ[i] = Math.max(latZ[i], sig.belt_clip_z[i] - 0.05);
            }
          } else {
            // Clipped belt alone at rail: unknown upward excursion above the flat rail.
            latZ[i] = sig.belt_clip_z[i] + archScale * arches[i] + 0.18 * p.respNoise[i];
          }
        }
        var pp = arrP5P95(latZ), p5 = pp[0], p95 = pp[1];
        var span = Math.max(1e-5, p95 - p5);
        vDraw = new Float64Array(n);
        for (i = 0; i < n; i++) vDraw[i] = vtL * (latZ[i] - p5) / span;
        qDraw = gradient(vDraw, dt);
        beltOut = hasBelt ? Float64Array.from(sig.belt_z) : latZ;
        if (hasDual) {
          chestOut = Float64Array.from(sig.chest_z);
        } else {
          var vSh2 = shiftInterp(vDraw, rcLag, fs), rc2 = zscore(vSh2);
          chestOut = new Float64Array(n);
          for (i = 0; i < n; i++) chestOut[i] = rc2[i] + 0.28 * p.rcNoise[i];
        }
      }

      var vZ = zscore(vDraw), vMed = medianVal(vDraw);
      var dhrArr = new Float64Array(n), ppgArr = new Float64Array(n), b0Arr = new Float64Array(n);
      for (i = 0; i < n; i++) {
        var ti = i * dt;
        dhrArr[i] = (rsaAmp / Math.SQRT2) * vZ[i] + p.mayerAmp * Math.sin(2 * Math.PI * p.mayerF * ti + p.mayerPh);
        ppgArr[i] = -pwaPct * vZ[i] + p.ppgNoiseAmp * p.ppgNoise[i];
        b0Arr[i] = mriGain * (vDraw[i] - vMed) + 0.04 * p.rcNoise[i];
      }
      beltD.push(beltOut);
      chestD.push(chestOut);
      flowD.push(qDraw);
      capnoD.push(capnogramFromFlow(qDraw, fs, deadL, etco2));
      dhrD.push(dhrArr);
      ppgD.push(ppgArr);
      boldD.push(twoPoolBold(qDraw, fs, deadL, etco2, cvr));
      b0D.push(b0Arr);
    }

    return {
      priors: pri,
      belt: envelope(beltD, n),
      chest_z: envelope(chestD, n),
      flow: envelope(flowD, n),
      capno: envelope(capnoD, n),
      dhr: envelope(dhrD, n),
      ppg: envelope(ppgD, n),
      bold: envelope(boldD, n),
      mri_b0: envelope(b0D, n)
    };
  }

  // ------------------------------------------------------------------
  // UI state, sidebar builder, and native-style Canvas strip renderer
  // ------------------------------------------------------------------
  var SENSOR_META = [
    { k: "belt", label: "Single belt" },
    { k: "clipped_belt", label: "Clipped belt (flat top)" },
    { k: "dual_rip", label: "Dual straps (chest + abd)" },
    { k: "ecg", label: "ECG (heartbeats)" },
    { k: "mri_b0", label: "MRI B0 head shift" },
    { k: "airflow", label: "Calibrated airflow" }
  ];

  var rState = {
    recKey: "schumann_older",
    obs: { belt: true },
    reveal: true,
    useDemo: true,
    demo: { age: 64, sex: "M", height_cm: 177, bmi: 26.0 },
    statusMsg: ""
  };

  var mounted = false;

  function currentRec() {
    var D = window.RECONSTRUCT_DATA;
    if (rState.recKey === "synthetic") return makeSyntheticRecording(rState.demo, D.fs, D.duration_s);
    return D.recordings[rState.recKey];
  }

  function loadRecDefaults(key) {
    rState.recKey = key;
    var rec = currentRec();
    rState.obs = {};
    rec.default_obs.forEach(function (k) { rState.obs[k] = true; });
    if (rec.real) {
      rState.demo = {
        age: rec.demo.age,
        sex: rec.demo.sex,
        height_cm: rec.demo.height_cm,
        bmi: rec.demo.bmi
      };
    }
    rState.statusMsg = "";
  }

  function demoMatchesReal(rec) {
    if (!rec.real) return true;
    var a = rec.demo, b = rState.demo;
    return a.age === b.age && a.sex === b.sex && a.height_cm === b.height_cm && Math.abs(a.bmi - b.bmi) < 0.05;
  }

  function buildUI() {
    var sb = $("reconstructSidebar"), pnl = $("reconstructPanel");
    if (!sb || !pnl || mounted) return;
    mounted = true;

    sb.innerHTML =
      '<div class="group first">' +
        '<h3>Recording</h3>' +
        '<div class="ctrl"><select id="recDataset" aria-label="Recording" style="width:100%"></select></div>' +
        '<p class="note" id="recSourceNote"></p>' +
      '</div>' +
      '<div class="group">' +
        '<h3>Observed sensors</h3>' +
        '<p class="note">Tick what was recorded. The rest are projected with 90% credible bands.</p>' +
        '<ul class="strips" id="recSensors"></ul>' +
        '<label style="display:block;margin-top:8px"><input type="checkbox" id="recReveal"> <span id="recRevealLbl">Reveal held-out real sensor</span></label>' +
      '</div>' +
      '<div class="group">' +
        '<h3>Person priors</h3>' +
        '<label style="display:block;margin-bottom:6px"><input type="checkbox" id="recUseDemo"> Use person demographics</label>' +
        '<p class="note" id="recDemoNote"></p>' +
        '<div id="recDemoSliders">' +
          '<div class="ctrl"><div class="row"><label for="recAge">Age</label><span class="val" id="recAgeVal"></span></div><input type="range" id="recAge" min="6" max="85" step="1"></div>' +
          '<div class="ctrl"><div class="row"><span>Sex</span><span class="opts"><label><input type="radio" name="recSex" value="F"> Female</label><label><input type="radio" name="recSex" value="M"> Male</label></span></div></div>' +
          '<div class="ctrl"><div class="row"><label for="recHeight">Height</label><span class="val" id="recHeightVal"></span></div><input type="range" id="recHeight" min="140" max="205" step="1"></div>' +
          '<div class="ctrl"><div class="row"><label for="recBmi">BMI</label><span class="val" id="recBmiVal"></span></div><input type="range" id="recBmi" min="17" max="42" step="0.5"></div>' +
        '</div>' +
        '<button type="button" class="linkbtn" id="recResetDemo" hidden style="margin-top:4px">Reset to participant’s values</button>' +
      '</div>';

    pnl.innerHTML =
      '<div class="rec-legend">' +
        '<span><i class="rec-sw rec-sw-obs"></i>Observed input</span>' +
        '<span><i class="rec-sw rec-sw-band"></i>Median &amp; 90% band</span>' +
        '<span id="recLegReal"><i class="rec-sw rec-sw-real"></i>Held-out reference</span>' +
        '<span class="rec-key">Line colour follows the sensor</span>' +
        '<span class="rec-msg" id="recMsg"></span>' +
      '</div>' +
      '<canvas id="recStrips" role="img" aria-label="Reconstructed breathing sensor array with 90 percent credible bands"></canvas>' +
      '<div class="rec-summary">' +
        '<h3>Reconstruction check</h3>' +
        '<div class="rec-diag" id="recNumbers"></div>' +
      '</div>';

    var sel = $("recDataset");
    var order = ["schumann_older", "schumann_young", "cpap_s24", "synthetic"];
    order.forEach(function (k) {
      var opt = document.createElement("option");
      opt.value = k;
      opt.textContent = k === "synthetic"
        ? "Synthetic person (full multi-sensor array)"
        : window.RECONSTRUCT_DATA.recordings[k].label;
      sel.appendChild(opt);
    });

    sel.addEventListener("change", function (e) { loadRecDefaults(e.target.value); syncAndDraw(); });
    $("recReveal").addEventListener("change", function (e) { rState.reveal = e.target.checked; syncAndDraw(); });
    $("recUseDemo").addEventListener("change", function (e) { rState.useDemo = e.target.checked; syncAndDraw(); });
    $("recAge").addEventListener("input", function (e) { rState.demo.age = Number(e.target.value); syncAndDraw(); });
    $("recHeight").addEventListener("input", function (e) { rState.demo.height_cm = Number(e.target.value); syncAndDraw(); });
    $("recBmi").addEventListener("input", function (e) { rState.demo.bmi = Number(e.target.value); syncAndDraw(); });
    sb.querySelectorAll('input[name="recSex"]').forEach(function (r) {
      r.addEventListener("change", function () { if (r.checked) { rState.demo.sex = r.value; syncAndDraw(); } });
    });
    $("recResetDemo").addEventListener("click", function () {
      var rec = currentRec();
      if (rec.real) {
        rState.demo = { age: rec.demo.age, sex: rec.demo.sex, height_cm: rec.demo.height_cm, bmi: rec.demo.bmi };
        syncAndDraw();
      }
    });

    var mRec = /[?&]rec=([a-z0-9_]+)/.exec(location.search);
    var initKey = mRec && (mRec[1] === "synthetic" || window.RECONSTRUCT_DATA.recordings[mRec[1]]) ? mRec[1] : "schumann_older";
    loadRecDefaults(initKey);
  }

  function renderSensorChecks(rec) {
    var ul = $("recSensors");
    ul.innerHTML = "";
    SENSOR_META.forEach(function (m) {
      var avail = rec.available.indexOf(m.k) >= 0;
      var li = document.createElement("li");
      if (!avail) li.className = "na";
      var lblText = m.label;
      if (rState.recKey === "cpap_s24" && m.k === "belt") lblText = "Single belt (abdomen)";
      li.innerHTML = '<label title="' + (avail ? "" : "Not recorded in this dataset") + '"><input type="checkbox"> ' + lblText + (avail ? "" : " (n/a)") + '</label>';
      var cb = li.querySelector("input");
      cb.checked = avail && !!rState.obs[m.k];
      cb.disabled = !avail;
      cb.addEventListener("change", function () {
        if (cb.checked) {
          if (m.k === "belt") { delete rState.obs.clipped_belt; delete rState.obs.dual_rip; }
          if (m.k === "clipped_belt") { delete rState.obs.belt; delete rState.obs.dual_rip; }
          if (m.k === "dual_rip") { delete rState.obs.belt; delete rState.obs.clipped_belt; }
          rState.obs[m.k] = true;
          rState.statusMsg = "";
        } else {
          var activeCount = Object.keys(rState.obs).filter(function (k) { return rState.obs[k]; }).length;
          if (activeCount <= 1) {
            cb.checked = true;
            rState.statusMsg = "Keep at least one observed sensor selected.";
            $("recMsg").textContent = rState.statusMsg;
            return;
          }
          delete rState.obs[m.k];
          rState.statusMsg = "";
        }
        syncAndDraw();
      });
      ul.appendChild(li);
    });
  }

  function niceTicks(lo, hi, maxN) {
    var span = hi - lo;
    if (span <= 0) return [lo];
    var raw = span / Math.max(1, maxN - 1);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var norm = raw / mag;
    var step = norm < 1.5 ? 1 : norm < 3.5 ? 2 : norm < 7.5 ? 5 : 10;
    step *= mag;
    var out = [], v = Math.ceil(lo / step - 1e-9) * step;
    for (; v <= hi + 1e-9 && out.length < 12; v += step) out.push(+v.toFixed(6));
    return out;
  }

  function buildStrips(rec, out) {
    var sig = rec.signals, o = rState.obs, strips = [];
    // Helper to add a strip.
    function push(id, name, unit, env, realArr, obsArr, opts) {
      opts = opts || {};
      strips.push({
        id: id, name: name, unit: unit, env: env,
        real: realArr || null, obs: obsArr || null,
        clipped: opts.clipped || null, rail: opts.rail,
        primary: !!opts.primary
      });
    }

    if (rState.recKey === "cpap_s24") {
      var beltObs = o.clipped_belt ? sig.belt_clip_z : (o.belt || o.dual_rip ? sig.belt_z : null);
      push("belt", "Abdomen strap", "z-score", out.belt, o.clipped_belt || !beltObs ? sig.belt_z : null, beltObs,
        o.clipped_belt ? { clipped: sig.clipped, rail: rec.clip_rail } : {});
      push("chest", "Chest strap", "z-score", out.chest_z, o.dual_rip ? null : sig.chest_z, o.dual_rip ? sig.chest_z : null,
        { primary: !!o.airflow });
      push("flow", "Calibrated airflow", "L/s", out.flow, o.airflow ? null : sig.flow_l_s, o.airflow ? sig.flow_l_s : null,
        { primary: !o.airflow });
      push("capno", "Capnograph (CO₂)", "mmHg", out.capno, null, null);
      push("dhr", "ECG heart-rate wave", "bpm", out.dhr, null, null);
      push("bold", "MRI BOLD CO₂ wave", "%", out.bold, null, null);
    } else if (rState.recKey === "synthetic") {
      var bObs = o.clipped_belt ? sig.belt_clip_z : (o.belt || o.dual_rip ? sig.belt_z : null);
      push("belt", "Respiratory belt", "z-score", out.belt, o.clipped_belt || !bObs ? sig.belt_z : null, bObs,
        o.clipped_belt ? { clipped: sig.clipped, rail: rec.clip_rail, primary: true } : { primary: !bObs && !o.airflow });
      if (o.mri_b0) push("mri_b0", "MRI B0 head shift", "mm", out.mri_b0, null, sig.mri_b0_mm);
      if (o.ecg) push("ecg_in", "ECG respiration (EDR)", "z-score", null, null, sig.ecg_wave_z);
      push("flow", "Calibrated airflow", "L/s", out.flow, o.airflow ? null : sig.flow_l_s, o.airflow ? sig.flow_l_s : null,
        { primary: !o.clipped_belt && !o.airflow && !!bObs });
      push("dhr", "ECG heart-rate wave", "bpm", out.dhr, sig.dhr_bpm, null, { primary: !!o.airflow });
      push("capno", "Capnograph (CO₂)", "mmHg", out.capno, sig.capno_mmhg, null);
      push("ppg", "Finger pulse (PPG)", "% env", out.ppg, sig.ppg_pct, null);
      push("bold", "MRI BOLD CO₂ wave", "%", out.bold, sig.bold_co2_pct, null);
    } else {
      // Schumann real recordings (S06 age 21, S38 age 64)
      var sObs = o.clipped_belt ? sig.belt_clip_z : (o.belt ? sig.belt_z : null);
      push("belt", "Respiratory belt", "z-score", out.belt, o.clipped_belt || !sObs ? sig.belt_z : null, sObs,
        o.clipped_belt ? { clipped: sig.clipped, rail: rec.clip_rail, primary: !!o.ecg } : { primary: !sObs });
      if (o.ecg) push("ecg_in", "ECG respiration (EDR)", "z-score", null, null, sig.ecg_wave_z);
      push("dhr", "ECG heart-rate wave", "bpm", out.dhr, sig.dhr_bpm, null, { primary: !!(o.belt || (o.clipped_belt && !o.ecg)) });
      push("flow", "Calibrated airflow", "L/s", out.flow, null, null);
      push("capno", "Capnograph (CO₂)", "mmHg", out.capno, null, null);
      push("ppg", "Finger pulse (PPG)", "% env", out.ppg, null, null);
      push("bold", "MRI BOLD CO₂ wave", "%", out.bold, null, null);
    }
    return strips;
  }

  function drawRecStrips(rec, strips, fs) {
    var cv = $("recStrips");
    if (!cv) return;
    var W = cv.parentElement.clientWidth || 760, narrow = W < 680;
    var h = narrow ? 88 : 96, top = 18, axisH = 30;
    var H = top + h * strips.length + axisH;
    var dpr = window.devicePixelRatio || 1;
    cv.style.width = W + "px"; cv.style.height = H + "px";
    cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    var ctx = cv.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    var nameW = narrow ? 96 : 154, x0 = nameW + 42, x1 = W - 8, plotH = h * strips.length;
    var n = rec.signals.belt_z.length, span = (n - 1) / fs;
    function X(i) { return x0 + (i / (n - 1)) * (x1 - x0); }

    // Clipped vertical spans across all strips when clipped belt is active.
    if (rState.obs.clipped_belt && rec.signals.clipped) {
      var cm = rec.signals.clipped, start = -1, labelled = false;
      ctx.save();
      ctx.beginPath(); ctx.rect(x0, 0, x1 - x0, H); ctx.clip();
      for (var c = 0; c <= n; c++) {
        var on = c < n && cm[c];
        if (on && start < 0) start = c;
        if (!on && start >= 0) {
          ctx.fillStyle = TH.rgba(ALT, 0.12);
          ctx.fillRect(X(start), top, Math.max(1.5, X(c - 1) - X(start)), plotH);
          if (!labelled) {
            ctx.fillStyle = ALT; ctx.font = "11.5px " + SANS;
            ctx.fillText("Rail clipped", clamp(X(start), x0, x1 - 70), 12);
            labelled = true;
          }
          start = -1;
        }
      }
      ctx.restore();
    }

    // Time grid (every 5 s major, 1 s minor).
    for (var s = 0; s <= Math.ceil(span); s++) {
      var gx = Math.round(x0 + (s / span) * (x1 - x0)) + 0.5;
      ctx.strokeStyle = (s % 5 === 0) ? LINE : GRID; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(gx, top); ctx.lineTo(gx, top + plotH); ctx.stroke();
    }
    ctx.fillStyle = MUTED; ctx.font = "12px " + SANS; ctx.textAlign = "center";
    for (s = 0; s <= Math.floor(span); s += 5) {
      var lx = x0 + (s / span) * (x1 - x0);
      if (lx >= x0 && lx <= x1) ctx.fillText(String(s), lx, top + plotH + 15);
    }
    ctx.fillText("Time (s)", (x0 + x1) / 2, H - 3);
    ctx.textAlign = "left";

    strips.forEach(function (st, idx) {
      var yTop = top + idx * h, yBot = yTop + h, col = rToneColour(st.id);
      ctx.strokeStyle = LINE; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(0, Math.round(yBot) + 0.5); ctx.lineTo(x1, Math.round(yBot) + 0.5); ctx.stroke();

      // Determine y range across band, observed, and (if revealed) real trace.
      var lo = Infinity, hi = -Infinity, i;
      function scan(a) { if (!a) return; for (i = 0; i < a.length; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; } }
      if (st.env && !(st.obs && !st.clipped)) { scan(st.env.p05); scan(st.env.p95); }
      scan(st.obs);
      if (rState.reveal && st.real) scan(st.real);
      if (!isFinite(lo)) { lo = -1; hi = 1; }
      if (hi - lo < 1e-6) { lo -= 0.5; hi += 0.5; }
      var pad = (hi - lo) * 0.10;
      lo -= pad; hi += pad;
      function Y(v) { return yBot - 7 - (v - lo) / (hi - lo) * (h - 14); }

      // Y ticks.
      var ticks = niceTicks(lo + pad, hi - pad, 5);
      var tstep = ticks.length > 1 ? ticks[1] - ticks[0] : 1;
      var dec = tstep >= 1 ? 0 : tstep >= 0.1 ? 1 : 2;
      ctx.font = "11px " + SANS; ctx.textAlign = "right";
      ticks.forEach(function (v) {
        var ty = Math.round(Y(v)) + 0.5;
        if (ty < yTop + 6 || ty > yBot - 4) return;
        ctx.strokeStyle = GRID; ctx.beginPath(); ctx.moveTo(x0, ty); ctx.lineTo(x1, ty); ctx.stroke();
        ctx.strokeStyle = MUTED; ctx.beginPath(); ctx.moveTo(x0 - 4, ty); ctx.lineTo(x0, ty); ctx.stroke();
        ctx.fillStyle = MUTED; ctx.fillText(fix(v, dec).replace("-", "−"), x0 - 6, ty + 3.5);
      });
      ctx.textAlign = "left";
      ctx.strokeStyle = LINE; ctx.beginPath(); ctx.moveTo(x0 + 0.5, yTop + 3); ctx.lineTo(x0 + 0.5, yBot - 2); ctx.stroke();

      // Plot area.
      ctx.save();
      ctx.beginPath(); ctx.rect(x0, yTop, x1 - x0, h); ctx.clip();

      // 90% credible band + median (whenever channel is projected or partially rescued).
      if (st.env && (!st.obs || st.clipped)) {
        ctx.fillStyle = TH.rgba(col, 0.16);
        ctx.beginPath();
        for (i = 0; i < n; i++) { if (i) ctx.lineTo(X(i), Y(st.env.p95[i])); else ctx.moveTo(X(i), Y(st.env.p95[i])); }
        for (i = n - 1; i >= 0; i--) ctx.lineTo(X(i), Y(st.env.p05[i]));
        ctx.closePath();
        ctx.fill();

        ctx.strokeStyle = col; ctx.lineWidth = 1.4;
        ctx.beginPath();
        for (i = 0; i < n; i++) { if (i) ctx.lineTo(X(i), Y(st.env.median[i])); else ctx.moveTo(X(i), Y(st.env.median[i])); }
        ctx.stroke();
      }

      // Observed input line.
      if (st.obs) {
        if (st.rail !== undefined) {
          ctx.strokeStyle = ALT; ctx.setLineDash([4, 4]); ctx.lineWidth = 1;
          ctx.beginPath(); ctx.moveTo(x0, Y(st.rail)); ctx.lineTo(x1, Y(st.rail)); ctx.stroke();
          ctx.setLineDash([]);
        }
        ctx.strokeStyle = col; ctx.lineWidth = 1.7;
        ctx.beginPath();
        for (i = 0; i < n; i++) { if (i) ctx.lineTo(X(i), Y(st.obs[i])); else ctx.moveTo(X(i), Y(st.obs[i])); }
        ctx.stroke();
        if (st.clipped) {
          ctx.fillStyle = ALT;
          for (i = 0; i < n; i += 2) {
            if (!st.clipped[i]) continue;
            ctx.beginPath(); ctx.arc(X(i), Y(st.obs[i]), 2.1, 0, 2 * Math.PI); ctx.fill();
          }
        }
      }

      // Revealed held-out real trace.
      if (rState.reveal && st.real) {
        ctx.strokeStyle = col; ctx.globalAlpha = 0.85; ctx.lineWidth = 1.4; ctx.setLineDash([5, 3]);
        ctx.beginPath();
        for (i = 0; i < n; i++) { if (i) ctx.lineTo(X(i), Y(st.real[i])); else ctx.moveTo(X(i), Y(st.real[i])); }
        ctx.stroke();
        ctx.setLineDash([]); ctx.globalAlpha = 1;
      }
      ctx.restore();

      // Left channel title, units, and status tag.
      ctx.fillStyle = col; ctx.fillRect(0, yTop + 9, 8, 8);
      ctx.fillStyle = INK; ctx.font = "600 13px " + SANS;
      ctx.fillText(st.name, 12, yTop + 18, nameW - 12);
      ctx.fillStyle = MUTED; ctx.font = "11.5px " + SANS;
      ctx.fillText(st.unit, 12, yTop + 34, nameW - 12);

      var tag = "", tagCol = MUTED;
      if (st.obs && st.clipped) { tag = "Observed (clipped)"; tagCol = ALT; }
      else if (st.obs) { tag = "Observed input"; tagCol = col; }
      else if (st.real && rState.reveal && st.env) {
        var sc = scoreAgainst(st.real, st.env);
        tag = "r " + fix(sc.r, 2) + " · " + Math.round(sc.cov) + "% in band";
        tagCol = INK;
      } else if (st.real) {
        tag = rec.real ? "Held-out real (hidden)" : "True signal (hidden)";
        tagCol = MUTED;
      } else {
        tag = "Projected (unobserved)";
        tagCol = MUTED;
      }
      ctx.fillStyle = tagCol; ctx.font = "500 11.5px " + SANS;
      ctx.fillText(tag, 12, yTop + 52, nameW - 12);
    });
  }

  // Dominant breathing rate (breaths/min) from the spectral peak between 6.6 and 42 breaths/min,
  // above the 0.1 Hz Mayer band in the heart-rate wave.
  function respRate(x, fs) {
    var n = x.length, m = 0, i;
    for (i = 0; i < n; i++) m += x[i];
    m /= n;
    var best = -1, bf = NaN, pw = [], fr = [];
    for (var f = 0.11; f <= 0.7 + 1e-9; f += 0.004) {
      var re = 0, im = 0, w = 2 * Math.PI * f / fs;
      for (i = 0; i < n; i++) { var v = x[i] - m; re += v * Math.cos(w * i); im -= v * Math.sin(w * i); }
      pw.push(re * re + im * im); fr.push(f);
    }
    for (i = 1; i < pw.length - 1; i++) if (pw[i] > best && pw[i] >= pw[i - 1] && pw[i] >= pw[i + 1]) { best = pw[i]; bf = i; }
    if (!isFinite(bf)) return NaN;
    var a = pw[bf - 1], b = pw[bf], c = pw[bf + 1], den = a - 2 * b + c, off = den !== 0 ? 0.5 * (a - c) / den : 0;
    return 60 * (fr[bf] + off * 0.004);
  }
  function medianWidth(env) {
    var w = new Float64Array(env.p05.length);
    for (var i = 0; i < w.length; i++) w[i] = env.p95[i] - env.p05[i];
    return medianVal(w);
  }

  // Quantitative check per reconstructed channel: held-out r, 90% coverage, median 90% width,
  // breathing-rate error and, for calibrated units, mean absolute error.
  function renderSummary(rec, strips, out, blindOut, fs) {
    var box = $("recNumbers");
    if (!box) return;
    var pri = out.priors, primary = null, rows = "";
    strips.forEach(function (st) {
      if (!st.env || (st.obs && !st.clipped)) return;
      var ref = rState.reveal && st.real, calib = st.unit !== "z-score", dec = st.unit === "L/s" ? 2 : st.unit === "mm" ? 2 : 1;
      var sc = ref ? scoreAgainst(st.real, st.env) : null, wMed = medianWidth(st.env);
      var rateErr = ref ? respRate(st.env.median, fs) - respRate(st.real, fs) : NaN, mae = NaN;
      if (ref && calib) { mae = 0; for (var i = 0; i < st.real.length; i++) mae += Math.abs(st.real[i] - st.env.median[i]); mae /= st.real.length; }
      if (ref && !primary && st.primary) primary = st;
      var c = rToneColour(st.id), dash = '<td class="na">\u2013</td>';
      rows += '<tr><th scope="row"><i class="sw" style="background:' + c + '"></i>' + st.name + '<small>' + (st.obs ? "rescued from clipped input" : ref ? "held-out reference" : "projected, no reference") + '</small></th>' +
        '<td class="u">' + st.unit + '</td>' +
        (ref ? '<td>' + fix(sc.r, 2) + '</td><td>' + Math.round(sc.cov) + '</td>' : dash + dash) +
        '<td>' + fix(wMed, dec) + '</td>' +
        (ref && isFinite(rateErr) ? '<td>' + (Math.abs(rateErr) < 0.05 ? "0.0" : (rateErr > 0 ? "+" : "\u2212") + fix(Math.abs(rateErr), 1)) + '</td>' : dash) +
        (ref && calib ? '<td>' + fix(mae, dec) + '</td>' : dash) + '</tr>';
    });
    var foot = (rState.useDemo ? "Demographic priors (" + rState.demo.age + " y, " + rState.demo.sex + ", " + rState.demo.height_cm + " cm, BMI " + fix(rState.demo.bmi, 1) + ")" : "Blind adult priors") +
      " \u00b7 prior Vt " + Math.round(pri.vtMed * 1000) + " mL \u00b7 RSA " + fix(Math.exp(pri.rsaLogMu), 1) + " bpm";
    if (primary && rState.useDemo && blindOut) {
      var bEnv = blindOut[primary.id === "chest" ? "chest_z" : primary.id];
      if (bEnv) {
        var pct = Math.round(100 * (medianWidth(primary.env) - medianWidth(bEnv)) / Math.max(1e-6, medianWidth(bEnv)));
        foot += " \u00b7 " + primary.name + " band width vs blind priors " + (pct >= 0 ? "+" : "\u2212") + Math.abs(pct) + "%";
      }
    }
    box.innerHTML = '<table><thead><tr><th scope="col">Channel</th><th scope="col">Unit</th><th scope="col"><i>r</i></th><th scope="col">Coverage, %</th>' +
      '<th scope="col">Median 90% width</th><th scope="col">Rate error, /min</th><th scope="col">MAE</th></tr></thead><tbody>' + rows + '</tbody></table>' +
      '<p class="note">' + (rState.reveal ? "" : "Reference hidden: tick the reveal box to score r, coverage, rate error and MAE. ") +
      "Coverage: share of samples inside the 90% band. Rate error: spectral breathing rate of the median minus the reference. " + foot + ".</p>";
  }


  function syncAndDraw() {
    if (!mounted || !window.RECONSTRUCT_DATA) return;
    var rec = currentRec();
    $("recDataset").value = rState.recKey;
    $("recSourceNote").textContent = rec.source_note;
    $("recReveal").checked = rState.reveal;
    $("recRevealLbl").textContent = rec.real ? "Reveal held-out real sensor" : "Reveal true synthetic signals";
    $("recLegReal").innerHTML = '<i class="rec-sw rec-sw-real"></i>' + (rec.real ? "Held-out real sensor" : "True synthetic signal");
    $("recLegReal").style.opacity = rState.reveal ? "1" : "0.45";
    $("recUseDemo").checked = rState.useDemo;
    $("recDemoNote").textContent = rState.useDemo
      ? (rec.real && rec.demo.height_estimated ? "Schumann lacks height; height starts at a sex-matched adult default." : "Tightens tidal volume, dead space, heart-rate RSA, and PPG priors.")
      : "Blind adult-wide priors (demographics ignored).";

    $("recAge").value = rState.demo.age;
    $("recAgeVal").textContent = rState.demo.age + " y";
    $("recHeight").value = rState.demo.height_cm;
    $("recHeightVal").textContent = rState.demo.height_cm + " cm";
    $("recBmi").value = rState.demo.bmi;
    $("recBmiVal").textContent = fix(rState.demo.bmi, 1);
    document.querySelectorAll('input[name="recSex"]').forEach(function (r) {
      r.checked = r.value === rState.demo.sex;
      r.disabled = !rState.useDemo && rec.real;
    });
    var dimSliders = !rState.useDemo && rec.real;
    $("recAge").disabled = dimSliders;
    $("recHeight").disabled = dimSliders;
    $("recBmi").disabled = dimSliders;
    $("recDemoSliders").style.opacity = dimSliders ? "0.45" : "1";
    $("recResetDemo").hidden = !rec.real || demoMatchesReal(rec);
    $("recMsg").textContent = rState.statusMsg;

    renderSensorChecks(rec);
    var fs = window.RECONSTRUCT_DATA.fs;
    var out = runReconstruction(rec, rState.obs, rState.useDemo, rState.demo, fs);
    var bKey = rState.recKey + "|" + Object.keys(rState.obs).sort().join(",") + (rec.real ? "" : "|" + rState.demo.age + "," + rState.demo.sex + "," + rState.demo.height_cm + "," + rState.demo.bmi);
    if (rState.useDemo && rState._blindKey !== bKey) {
      rState._blindKey = bKey;
      rState._blindOut = runReconstruction(rec, rState.obs, false, rState.demo, fs);
    }
    var blindOut = rState.useDemo ? rState._blindOut : null;
    var strips = buildStrips(rec, out);
    drawRecStrips(rec, strips, fs);
    renderSummary(rec, strips, out, blindOut, fs);
  }

  window.ReconstructView = {
    activate: function () {
      buildUI();
      syncAndDraw();
    },
    resize: function () {
      if (mounted) syncAndDraw();
    }
  };
})();
