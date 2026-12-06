/*
 * Architecture workspace: a five-band multi-timescale technical datasheet.
 * One 180 s simulation from BreathSim.simulate() drives every band at its
 * native timescale (180 s drive, 12 s mechanics, 90 s two-pool CO2/BOLD,
 * 60 s + 5 s cardiorespiratory, and native-fs forward sensors + 90% replay).
 */
(function (root) {
  "use strict";
  var App = root.Phrenic, S = root.BreathSim, T = root.PhrenicTheme, PL = root.PhrenicPlot;
  function $(id) { return document.getElementById(id); }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }

  var PRESETS = [
    { id: "narrow_sigh", label: "Moderate narrowing + sigh",
      params: { preset: "moderate_bronchoconstriction", sigh_times_s: [52, 124], sigh_scale: 2.0, belt_clip_quantile: 0.90, mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 3 } },
    { id: "quiet_rest", label: "Quiet rest",
      params: { preset: "quiet_rest", sigh_times_s: [55], sigh_scale: 2.1, mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 2 } },
    { id: "cheyne_stokes", label: "Cheyne–Stokes",
      params: { preset: "cheyne_stokes", mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 4 } },
    { id: "obstructive_apnoea", label: "Obstructive apnoea",
      params: { preset: "obstructive_apnoea", mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 5 } },
    { id: "healthy_ageing", label: "Healthy ageing",
      params: { preset: "healthy_ageing", sigh_times_s: [58], sigh_scale: 2.0, mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 6 } },
    { id: "sigh_clip", label: "Sigh + clipped belt",
      params: { preset: "quiet_rest", rate_bpm: 20, sigh_times_s: [52, 118], sigh_scale: 2.3, hold_intervals_s: [[92, 6]], hold_phase: "peak", belt_clip_quantile: 0.86, mri_tr_s: 2.0, mri_shots_per_tr: 8, capno_delay_s: 0.0, noise_level: 0.008, seed: 7 } }
  ];
  var BY_ID = {}; PRESETS.forEach(function (p) { BY_ID[p.id] = p; });

  // Exact JS port of phrenic.gas.simulate_two_pool_co2 (src/phrenic/gas.py).
  function twoPoolCO2(flow, fs, deadSpaceL) {
    var n = flow.length, dt = 1 / fs, pbDry = 713.0, beta = 0.0040;
    var vAlv = 2.8, vStore = 18.0, qBlood = 5.0 / 60.0, gBlood = qBlood * beta;
    var qFresh = new Float64Array(n), inspVol = 0, vaSum = 0, i;
    for (i = 0; i < n; i++) {
      var q = flow[i];
      if (q > 0) {
        var next = inspVol + q * dt;
        if (next > deadSpaceL) qFresh[i] = Math.min(q, (next - Math.max(inspVol, deadSpaceL)) / dt);
        inspVol = next;
      } else if (q < -1e-4) {
        inspVol = 0;
      }
      vaSum += qFresh[i];
    }
    var vaMean = Math.max(1e-4, vaSum / n), pInit = 40.0, vco2 = vaMean * (pInit / pbDry);
    var pa = pInit, pv = pa + vco2 / gBlood;
    var paArr = new Float64Array(n), invVa = pbDry / vAlv, invVs = 1 / (vStore * beta);
    var sub = Math.max(1, Math.ceil(dt / 0.02)), h = dt / sub, s;
    for (i = 0; i < n; i++) {
      paArr[i] = pa;
      var qf = qFresh[i];
      for (s = 0; s < sub; s++) {
        var flux = gBlood * (pv - pa);
        pa = Math.max(10, pa + h * invVa * (flux - qf * (pa / pbDry)));
        pv = Math.max(15, pv + h * invVs * (vco2 - flux));
      }
    }
    var aArt = Math.exp(-dt / 1.5), paco2 = new Float64Array(n), y = 0;
    for (i = 0; i < n; i++) { y = aArt * y + (1 - aArt) * (paArr[i] - paArr[0]); paco2[i] = y + paArr[0]; }
    var sorted = Array.from(paco2).sort(function (a, b) { return a - b; });
    var med = sorted[Math.floor(n / 2)], shift = Math.max(0, Math.round(5.0 * fs));
    var aB = Math.exp(-dt / 3.5), z1 = 0, z2 = 0, bold = new Float64Array(n);
    for (i = 0; i < n; i++) {
      var d = i >= shift ? (paco2[i - shift] - med) : 0;
      z1 = aB * z1 + (1 - aB) * d;
      z2 = aB * z2 + (1 - aB) * z1;
      bold[i] = 0.45 * z2;
    }
    return { paco2: paco2, bold: bold };
  }

  // Instantaneous heart rate (bpm) and PPG pulse-height envelope on the native clock.
  function cardiacSeries(sim) {
    var beats = sim.beats || [], n = sim.n, fs = sim.fs, hr = new Float64Array(n), pwa = new Float64Array(n);
    var tMid = [], hrPts = [], pwaPts = [], i, k;
    for (i = 1; i < beats.length; i++) {
      var rr = beats[i] - beats[i - 1];
      if (rr > 0.3 && rr < 2.2) {
        tMid.push(0.5 * (beats[i] + beats[i - 1]));
        hrPts.push(60 / rr);
      }
    }
    var ppg = sim.ppg;
    for (i = 0; i < beats.length; i++) {
      var c = Math.round(beats[i] * fs), lo = Math.max(0, c - Math.round(0.15 * fs)), hi = Math.min(n - 1, c + Math.round(0.45 * fs));
      var mn = Infinity, mx = -Infinity;
      for (k = lo; k <= hi; k++) { if (ppg[k] < mn) mn = ppg[k]; if (ppg[k] > mx) mx = ppg[k]; }
      if (isFinite(mn) && isFinite(mx)) pwaPts.push([beats[i], mx - mn]);
    }
    function interp(ptsT, ptsY, out) {
      if (!ptsT.length) return;
      var j = 0;
      for (var m = 0; m < n; m++) {
        var t = m / fs;
        while (j + 1 < ptsT.length && ptsT[j + 1] < t) j++;
        if (t <= ptsT[0]) out[m] = ptsY[0];
        else if (j + 1 >= ptsT.length) out[m] = ptsY[ptsY.length - 1];
        else {
          var u = (t - ptsT[j]) / Math.max(1e-6, ptsT[j + 1] - ptsT[j]);
          out[m] = ptsY[j] + u * (ptsY[j + 1] - ptsY[j]);
        }
      }
    }
    interp(tMid, hrPts, hr);
    interp(pwaPts.map(function (p) { return p[0]; }), pwaPts.map(function (p) { return p[1]; }), pwa);
    return { hr: hr, pwa: pwa };
  }

  // Compact deterministic Monte Carlo 90% credible band around latent volume (as in replay.py).
  function replayBand(sim, t0, span) {
    var fs = sim.fs, i0 = Math.max(0, Math.floor(t0 * fs)), i1 = Math.min(sim.n - 1, Math.ceil((t0 + span) * fs));
    var len = i1 - i0 + 1, rng = S._internal.makeRng(17), nDraws = 24;
    var times = new Float64Array(len), truth = new Float64Array(len);
    var med = new Float64Array(len), p05 = new Float64Array(len), p95 = new Float64Array(len);
    var draws = [], d, i;
    for (i = 0; i < len; i++) { times[i] = (i0 + i) / fs - t0; truth[i] = sim.volume[i0 + i]; }
    var vRange = 0.001, vmin = Infinity, vmax = -Infinity;
    for (i = 0; i < len; i++) { if (truth[i] < vmin) vmin = truth[i]; if (truth[i] > vmax) vmax = truth[i]; }
    vRange = Math.max(0.15, vmax - vmin);
    for (d = 0; d < nDraws; d++) {
      var scale = Math.exp(rng.normal() * 0.16), lag = Math.round(rng.normal() * 0.14 * fs), offset = rng.normal() * 0.03 * vRange;
      var row = new Float64Array(len), ph = rng.uniform() * 6.283, nf = 0.18 + rng.uniform() * 0.25;
      for (i = 0; i < len; i++) {
        var src = clamp(i0 + i + lag, 0, sim.n - 1);
        var clipExtra = sim.clipped && sim.clipped[src] ? 0.14 * vRange * rng.normal() : 0;
        row[i] = Math.max(0, sim.volume[src] * scale + offset + 0.045 * vRange * Math.sin(6.283 * nf * times[i] + ph) + clipExtra);
      }
      draws.push(row);
    }
    var col = new Float64Array(nDraws);
    for (i = 0; i < len; i++) {
      for (d = 0; d < nDraws; d++) col[d] = draws[d][i];
      col.sort();
      p05[i] = col[Math.floor(0.05 * (nDraws - 1))];
      med[i] = col[Math.floor(0.50 * (nDraws - 1))];
      p95[i] = col[Math.ceil(0.95 * (nDraws - 1))];
    }
    return { t: times, truth: truth, med: med, p05: p05, p95: p95 };
  }

  // Minimal flat dual-axis & band plotting helper for technical datasheet panels.
  function drawDatasheetChart(cv, o) {
    var w = Math.max(180, Math.round(cv.parentElement.clientWidth || 320)), h = o.h || 175;
    var ctx = PL.setup(cv, w, h);
    var padR = o.rightAxis ? 46 : 12, padL = o.padL || 44, padB = 28;
    ctx.font = "600 12px " + T.sans;
    var titleW = o.title ? ctx.measureText(o.title).width : 0;
    ctx.font = "11px " + T.sans;
    var legW = 0;
    if (o.legend && o.legend.length) {
      o.legend.forEach(function (lg) { legW += ctx.measureText(lg.label).width + 28; });
    }
    var twoLineHead = !!(o.title && legW && (titleW + legW + 12 > (w - padR - padL)));
    var padT = twoLineHead ? 36 : 22;
    var box = { l: padL, r: w - padR, t: padT, b: h - padB };
    var t0 = o.t0 || 0, t1 = o.t1 || 10;
    function X(t) { return box.l + (t - t0) / Math.max(1e-6, t1 - t0) * (box.r - box.l); }
    function rangeOf(list) {
      var lo = Infinity, hi = -Infinity;
      list.forEach(function (s) {
        for (var i = 0; i < s.y.length; i++) {
          var tx = s.t ? s.t[i] : (i / s.fs);
          if (tx < t0 || tx > t1) continue;
          var v = s.y[i]; if (!isFinite(v)) continue;
          if (v < lo) lo = v; if (v > hi) hi = v;
        }
      });
      if (!isFinite(lo) || !isFinite(hi)) return [0, 1];
      if (o.includeZero) { lo = Math.min(lo, 0); hi = Math.max(hi, 0); }
      if (hi - lo < 1e-4) { lo -= 0.5; hi += 0.5; }
      var m = (hi - lo) * 0.12;
      return [lo - m, hi + m];
    }
    var leftSeries = o.series.filter(function (s) { return !s.right; });
    var rightSeries = o.series.filter(function (s) { return s.right; });
    var lr = o.yLim || rangeOf(leftSeries);
    var rr = rightSeries.length ? (o.yLimR || rangeOf(rightSeries)) : null;
    function YL(v) { return box.b - (v - lr[0]) / Math.max(1e-6, lr[1] - lr[0]) * (box.b - box.t); }
    function YR(v) { return box.b - (v - rr[0]) / Math.max(1e-6, rr[1] - rr[0]) * (box.b - box.t); }

    ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, w, h);
    ctx.font = "600 12px " + T.sans; ctx.fillStyle = T.ink; ctx.textAlign = "left";
    if (o.title) ctx.fillText(o.title, box.l, 13);

    // Inline right-aligned legend in top margin
    if (o.legend && o.legend.length) {
      ctx.font = "11px " + T.sans;
      var ly = twoLineHead ? 27 : 13;
      var rx = twoLineHead ? box.l : box.r;
      if (twoLineHead) {
        for (var lf = 0; lf < o.legend.length; lf++) {
          var lgf = o.legend[lf];
          if (lgf.band) {
            ctx.fillStyle = lgf.color; ctx.globalAlpha = 0.25; ctx.fillRect(rx, ly - 8, 12, 8); ctx.globalAlpha = 1;
          } else if (lgf.dots) {
            ctx.fillStyle = lgf.color; ctx.beginPath(); ctx.arc(rx + 6, ly - 4, 2.6, 0, 6.283); ctx.fill();
          } else {
            ctx.strokeStyle = lgf.color; ctx.lineWidth = 1.6; ctx.setLineDash(lgf.dash || []);
            ctx.beginPath(); ctx.moveTo(rx, ly - 4); ctx.lineTo(rx + 12, ly - 4); ctx.stroke(); ctx.setLineDash([]);
          }
          rx += 16;
          ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lgf.label, rx, ly);
          rx += ctx.measureText(lgf.label).width + 10;
        }
      } else {
      for (var li = o.legend.length - 1; li >= 0; li--) {
        var lg = o.legend[li], tw = ctx.measureText(lg.label).width;
        rx -= tw;
        ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lg.label, rx, 13);
        rx -= 18;
        if (lg.band) {
          ctx.fillStyle = lg.color; ctx.globalAlpha = 0.25; ctx.fillRect(rx, 5, 14, 8); ctx.globalAlpha = 1;
        } else if (lg.dots) {
          ctx.fillStyle = lg.color; ctx.beginPath(); ctx.arc(rx + 7, 9, 2.8, 0, 6.283); ctx.fill();
        } else {
          ctx.strokeStyle = lg.color; ctx.lineWidth = 1.6; ctx.setLineDash(lg.dash || []);
          ctx.beginPath(); ctx.moveTo(rx, 9); ctx.lineTo(rx + 14, 9); ctx.stroke(); ctx.setLineDash([]);
        }
        rx -= 10;
      }
      }
    }

    // Grid & ticks
    var xt = PL.niceTicks(t0, t1, o.xTicks || 5), yt = PL.niceTicks(lr[0], lr[1], 4);
    var xs = xt.length > 1 ? xt[1] - xt[0] : 1, ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    ctx.font = "10.5px " + T.sans;
    xt.forEach(function (v) {
      var px = Math.round(X(v)) + 0.5;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(px, box.t); ctx.lineTo(px, box.b); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(PL.tickText(v - (o.xOffset || 0), xs), px, box.b + 13);
    });
    yt.forEach(function (v) {
      var py = Math.round(YL(v)) + 0.5;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      ctx.fillStyle = o.leftColor || T.muted; ctx.textAlign = "right"; ctx.fillText(PL.tickText(v, ys), box.l - 5, py + 3.5);
    });
    if (rr) {
      var ytr = PL.niceTicks(rr[0], rr[1], 4), ysr = ytr.length > 1 ? ytr[1] - ytr[0] : 1;
      ytr.forEach(function (v) {
        var py = Math.round(YR(v)) + 0.5;
        ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "left"; ctx.fillText(PL.tickText(v, ysr), box.r + 5, py + 3.5);
      });
    }
    ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(box.l + 0.5, box.t); ctx.lineTo(box.l + 0.5, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    if (rr) { ctx.beginPath(); ctx.moveTo(box.r + 0.5, box.t); ctx.lineTo(box.r + 0.5, box.b + 0.5); ctx.stroke(); }

    if (o.xLabel) { ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(o.xLabel, (box.l + box.r) / 2, h - 4); }
    if (o.yLabel) { ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.fillStyle = o.leftColor || T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
    if (o.yLabelR && rr) { ctx.save(); ctx.translate(w - 9, (box.t + box.b) / 2); ctx.rotate(Math.PI / 2); ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabelR, 0, 0); ctx.restore(); }

    // Clip & draw bands / series
    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    if (o.spans) {
      o.spans.forEach(function (sp) {
        if (sp[1] < t0 || sp[0] > t1) return;
        ctx.fillStyle = sp[2] || T.alt[0]; ctx.globalAlpha = 0.12;
        ctx.fillRect(X(Math.max(t0, sp[0])), box.t, Math.max(2, X(Math.min(t1, sp[1])) - X(Math.max(t0, sp[0]))), box.b - box.t);
        ctx.globalAlpha = 1;
      });
    }
    if (o.band) {
      var b = o.band, Yb = b.right ? YR : YL;
      ctx.beginPath();
      for (var bi = 0; bi < b.t.length; bi++) { if (bi === 0) ctx.moveTo(X(b.t[bi]), Yb(b.hi[bi])); else ctx.lineTo(X(b.t[bi]), Yb(b.hi[bi])); }
      for (var bj = b.t.length - 1; bj >= 0; bj--) ctx.lineTo(X(b.t[bj]), Yb(b.lo[bj]));
      ctx.closePath(); ctx.fillStyle = b.color; ctx.globalAlpha = 0.22; ctx.fill(); ctx.globalAlpha = 1;
    }
    o.series.forEach(function (s) {
      var Yf = s.right ? YR : YL;
      if (s.dots) {
        ctx.fillStyle = s.color;
        for (var i = 0; i < s.y.length; i++) {
          var tx = s.t ? s.t[i] : (i / s.fs);
          if (tx < t0 || tx > t1) continue;
          ctx.beginPath(); ctx.arc(X(tx), Yf(s.y[i]), 2.6, 0, 6.283); ctx.fill();
        }
        return;
      }
      var iStart = s.t ? PL.firstAt(s.t, t0) : Math.max(0, Math.floor(t0 * s.fs));
      var iEnd = s.t ? Math.min(s.t.length - 1, PL.firstAt(s.t, t1) + 1) : Math.min(s.y.length - 1, Math.ceil(t1 * s.fs));
      var visN = Math.max(1, iEnd - iStart);
      var step = s.noDecimate ? 1 : Math.max(1, Math.floor(visN / Math.max(600, (box.r - box.l) * 2.5)));
      ctx.beginPath();
      var started = false;
      for (var i = iStart; i <= iEnd; i += step) {
        var tx = s.t ? s.t[i] : (i / s.fs);
        if (tx < t0 || tx > t1) continue;
        var v = s.y[i];
        if (!isFinite(v)) { started = false; continue; }
        if (!started) { ctx.moveTo(X(tx), Yf(v)); started = true; } else ctx.lineTo(X(tx), Yf(v));
      }
      ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.45; ctx.setLineDash(s.dash || []);
      ctx.stroke(); ctx.setLineDash([]);
    });
    if (o.marks) {
      ctx.font = "600 10.5px " + T.sans;
      o.marks.forEach(function (mk) {
        if (mk.t < t0 || mk.t > t1) return;
        var px = X(mk.t);
        ctx.strokeStyle = mk.color || T.ink; ctx.lineWidth = 1; ctx.setLineDash([2, 2]);
        ctx.beginPath(); ctx.moveTo(px, box.t); ctx.lineTo(px, box.b); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = mk.color || T.ink; ctx.textAlign = px > box.r - 45 ? "right" : "left";
        ctx.fillText(mk.label, px + (px > box.r - 45 ? -4 : 4), box.t + 12);
      });
    }
    ctx.restore();
  }

  function drawMiniLoop(cv, xs, ys, i0, i1, color, title, xLbl, yLbl) {
    var w = Math.max(150, Math.round(cv.parentElement.clientWidth || 180)), h = 165;
    PL.loop(cv, {
      segments: [{ xs: xs, ys: ys, lo: i0, hi: i1, color: color, width: 1.5, dot: true }],
      xLabel: xLbl, yLabel: yLbl, xFromZero: xLbl.indexOf("V") === 0
    });
    var ctx = cv.getContext("2d");
    ctx.save(); ctx.scale(root.devicePixelRatio || 1, root.devicePixelRatio || 1);
    ctx.font = "600 11.5px " + T.sans; ctx.fillStyle = T.ink; ctx.textAlign = "left";
    ctx.fillText(title, 44, 13);
    ctx.restore();
  }

  // Inline vector schematics (zero raster blur, crisp 1 px lines matching the datasheet)
  var SVG_DRIVE =
    '<svg class="arch-svg" viewBox="0 0 320 132" role="img" aria-label="Neural pacemaker, AR(1) and OU slow drift, and glottic gate schematic">' +
      '<defs><marker id="ar-gold" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#c98a18"/></marker></defs>' +
      '<text x="160" y="14" text-anchor="middle" font-size="11" font-weight="600" fill="#0b1e33">Rhythm generator (pacemaker + drift)</text>' +
      '<rect x="26" y="34" width="96" height="44" fill="#fffdf7" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="74" y="52" text-anchor="middle" font-size="10" font-weight="600" fill="#0b1e33">AR(1) + OU drift</text>' +
      '<text x="74" y="66" text-anchor="middle" font-size="9.5" fill="#586577">φ_t, φ_d, τ = 50 s</text>' +
      '<circle cx="152" cy="56" r="10" fill="#fff" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="152" y="60" text-anchor="middle" font-size="12" fill="#0b1e33">+</text>' +
      '<text x="152" y="32" text-anchor="middle" font-size="9.5" fill="#586577">f₀, V_t</text>' +
      '<line x1="152" y1="36" x2="152" y2="45" stroke="#c98a18" stroke-width="1.2" marker-end="url(#ar-gold)"/>' +
      '<line x1="122" y1="56" x2="141" y2="56" stroke="#c98a18" stroke-width="1.2" marker-end="url(#ar-gold)"/>' +
      '<rect x="184" y="34" width="96" height="44" fill="#fffdf7" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="232" y="52" text-anchor="middle" font-size="10" font-weight="600" fill="#0b1e33">Glottic gate g(t)</text>' +
      '<text x="232" y="66" text-anchor="middle" font-size="9.5" fill="#586577">holds · swallows · OSA</text>' +
      '<line x1="162" y1="56" x2="183" y2="56" stroke="#c98a18" stroke-width="1.2" marker-end="url(#ar-gold)"/>' +
      '<line x1="280" y1="56" x2="310" y2="56" stroke="#c98a18" stroke-width="1.4" marker-end="url(#ar-gold)"/>' +
      '<text x="295" y="48" text-anchor="middle" font-size="10" font-weight="600" fill="#c98a18">P_mus</text>' +
      '<path d="M232,78 L232,108 L74,108 L74,79" fill="none" stroke="#c98a18" stroke-width="1" stroke-dasharray="3,2" marker-end="url(#ar-gold)"/>' +
      '<text x="152" y="121" text-anchor="middle" font-size="9.5" fill="#586577">Post-sigh recovery &amp; breath-to-breath memory</text>' +
    '</svg>';

  var SVG_MECH =
    '<svg class="arch-svg" viewBox="0 0 320 148" role="img" aria-label="Two-unit Rohrer-RC lung and Konno-Mead chest-wall circuit">' +
      '<defs><marker id="ar-air" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#007a70"/></marker></defs>' +
      '<!-- Compact anatomical cutaway silhouette -->' +
      '<g transform="translate(8,12)">' +
        '<rect x="38" y="4" width="10" height="30" rx="2" fill="#e2d4cc" stroke="#586577" stroke-width="1"/>' +
        '<path d="M38,34 C18,38 8,66 10,98 C22,102 36,98 40,90 Z" fill="#e7a6a6" stroke="#8a4a4a" stroke-width="1.1"/>' +
        '<path d="M48,34 L62,48 M62,48 L74,40 M62,48 L78,56 M62,48 L72,72 M48,34 L60,64 L76,84" fill="none" stroke="#007a70" stroke-width="1.6" stroke-linecap="round"/>' +
        '<ellipse cx="47" cy="70" rx="10" ry="13" fill="#b8322c" opacity="0.85"/>' +
        '<path d="M8,104 Q45,88 84,104" fill="none" stroke="#c98a18" stroke-width="2.4"/>' +
        '<path d="M34,8 Q30,52 26,95" fill="none" stroke="#c98a18" stroke-width="1.3" stroke-dasharray="3,2"/>' +
        '<text x="45" y="122" text-anchor="middle" font-size="9" fill="#586577">Intact R · Cutaway L</text>' +
      '</g>' +
      '<!-- Two-unit parallel RC circuit -->' +
      '<g transform="translate(114,8)">' +
        '<text x="98" y="10" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">2-unit RC lung + Konno–Mead</text>' +
        '<text x="12" y="64" text-anchor="middle" font-size="10" font-weight="600" fill="#c98a18">P_mus</text>' +
        '<line x1="28" y1="60" x2="46" y2="60" stroke="#0b1e33" stroke-width="1.2"/>' +
        '<line x1="46" y1="36" x2="46" y2="84" stroke="#0b1e33" stroke-width="1.2"/>' +
        '<line x1="46" y1="36" x2="62" y2="36" stroke="#007a70" stroke-width="1.2"/>' +
        '<rect x="62" y="27" width="38" height="18" fill="#f0faf8" stroke="#007a70" stroke-width="1.1"/>' +
        '<text x="81" y="39" text-anchor="middle" font-size="9.5" fill="#0b1e33">R_fast</text>' +
        '<line x1="100" y1="36" x2="116" y2="36" stroke="#007a70" stroke-width="1.2"/>' +
        '<line x1="116" y1="27" x2="116" y2="45" stroke="#007a70" stroke-width="1.5"/>' +
        '<line x1="122" y1="27" x2="122" y2="45" stroke="#007a70" stroke-width="1.5"/>' +
        '<text x="119" y="23" text-anchor="middle" font-size="8.5" fill="#586577">C/2</text>' +
        '<line x1="122" y1="36" x2="146" y2="36" stroke="#007a70" stroke-width="1.2" marker-end="url(#ar-air)"/>' +
        '<text x="172" y="39" text-anchor="middle" font-size="9.5" fill="#007a70">V_fast</text>' +
        '<line x1="46" y1="84" x2="62" y2="84" stroke="#c8501c" stroke-width="1.2"/>' +
        '<rect x="62" y="75" width="38" height="18" fill="#fff5f0" stroke="#c8501c" stroke-width="1.1"/>' +
        '<text x="81" y="87" text-anchor="middle" font-size="9.5" fill="#0b1e33">R_slow</text>' +
        '<line x1="100" y1="84" x2="116" y2="84" stroke="#c8501c" stroke-width="1.2"/>' +
        '<line x1="116" y1="75" x2="116" y2="93" stroke="#c8501c" stroke-width="1.5"/>' +
        '<line x1="122" y1="75" x2="122" y2="93" stroke="#c8501c" stroke-width="1.5"/>' +
        '<text x="119" y="71" text-anchor="middle" font-size="8.5" fill="#586577">C/2</text>' +
        '<line x1="122" y1="84" x2="146" y2="84" stroke="#c8501c" stroke-width="1.2"/>' +
        '<text x="172" y="87" text-anchor="middle" font-size="9.5" fill="#c8501c">V_slow</text>' +
        '<rect x="46" y="106" width="144" height="22" fill="#f4f8fc" stroke="#2b5d8a" stroke-width="1.1"/>' +
        '<text x="118" y="120" text-anchor="middle" font-size="9.5" font-weight="600" fill="#2b5d8a">V_rc + V_ab = V  (lag τ_cw)</text>' +
      '</g>' +
    '</svg>';

  var SVG_GAS =
    '<svg class="arch-svg" viewBox="0 0 320 124" role="img" aria-label="Two-pool alveolar and blood CO2 exchange driving cortical BOLD">' +
      '<defs><marker id="ar-co2" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#6d4c9f"/></marker></defs>' +
      '<rect x="12" y="34" width="84" height="52" fill="#f8f5fc" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="54" y="55" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">Alveolar</text>' +
      '<text x="54" y="70" text-anchor="middle" font-size="9.5" fill="#6d4c9f">P_A CO₂ (2.8 L)</text>' +
      '<line x1="96" y1="50" x2="128" y2="50" stroke="#6d4c9f" stroke-width="1.2" marker-end="url(#ar-co2)"/>' +
      '<line x1="128" y1="70" x2="96" y2="70" stroke="#6d4c9f" stroke-width="1.2" marker-end="url(#ar-co2)"/>' +
      '<text x="112" y="44" text-anchor="middle" font-size="9" fill="#586577">Q̇_b</text>' +
      '<text x="112" y="83" text-anchor="middle" font-size="9" fill="#586577">V̇_CO2</text>' +
      '<rect x="129" y="34" width="86" height="52" fill="#f8f5fc" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="172" y="55" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">Blood / tissue</text>' +
      '<text x="172" y="70" text-anchor="middle" font-size="9.5" fill="#6d4c9f">P_a CO₂ (18 L)</text>' +
      '<line x1="215" y1="60" x2="244" y2="60" stroke="#6d4c9f" stroke-width="1.2" stroke-dasharray="3,2" marker-end="url(#ar-co2)"/>' +
      '<path d="M250,62 C250,40 272,30 292,38 C306,44 310,62 300,76 C292,84 276,82 268,78 C258,76 250,72 250,62 Z" fill="#ede6f7" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="279" y="57" text-anchor="middle" font-size="10" font-weight="600" fill="#6d4c9f">BOLD</text>' +
      '<text x="279" y="70" text-anchor="middle" font-size="9" fill="#586577">Δ 5–15 s</text>' +
      '<text x="160" y="110" text-anchor="middle" font-size="9.5" fill="#586577">Fresh alveolar flow beyond dead space (0.15 L) → PaCO₂ → CVR</text>' +
    '</svg>';

  var SVG_CARD =
    '<svg class="arch-svg" viewBox="0 0 320 124" role="img" aria-label="Shared cardiac beat clock combining respiratory sinus arrhythmia and 0.1 Hz Mayer waves">' +
      '<defs><marker id="ar-hr" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#b8322c"/></marker></defs>' +
      '<text x="160" y="14" text-anchor="middle" font-size="11" font-weight="600" fill="#0b1e33">Shared beat clock (RSA + Mayer)</text>' +
      '<text x="10" y="44" font-size="9.5" fill="#007a70">V(t) · RSA</text>' +
      '<text x="10" y="78" font-size="9.5" fill="#586577">Mayer (~0.1 Hz)</text>' +
      '<line x1="82" y1="41" x2="112" y2="54" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<line x1="82" y1="75" x2="112" y2="62" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<circle cx="122" cy="58" r="11" fill="#fff5f5" stroke="#b8322c" stroke-width="1.2"/>' +
      '<text x="122" y="62" text-anchor="middle" font-size="12" font-weight="600" fill="#b8322c">Σ</text>' +
      '<line x1="133" y1="58" x2="155" y2="58" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<rect x="156" y="42" width="62" height="32" fill="#fff5f5" stroke="#b8322c" stroke-width="1.2"/>' +
      '<text x="187" y="61" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">f_HR(t)</text>' +
      '<path d="M218,52 L238,52 L238,40 L254,40" fill="none" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<path d="M218,64 L238,64 L238,76 L254,76" fill="none" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<rect x="255" y="28" width="54" height="24" fill="#fff" stroke="#b8322c" stroke-width="1.1"/>' +
      '<text x="282" y="43" text-anchor="middle" font-size="10" font-weight="600" fill="#b8322c">ECG(t)</text>' +
      '<rect x="255" y="64" width="54" height="24" fill="#fff" stroke="#b8322c" stroke-width="1.1"/>' +
      '<text x="282" y="79" text-anchor="middle" font-size="10" font-weight="600" fill="#b8322c">PPG(t)</text>' +
      '<text x="160" y="110" text-anchor="middle" font-size="9.5" fill="#586577">QRS tilt + pulsus paradoxus + dynamic PTT on one beat train</text>' +
    '</svg>';

  var OBS_MATRIX =
    '<div class="arch-obs">' +
      '<div class="arch-obs-title">Observability (sensors × traits)</div>' +
      '<table><thead><tr><th>Sensor</th><th>P_mus</th><th>V / Q</th><th>PaCO₂</th><th>BOLD</th><th>HR</th><th>Artefact</th></tr></thead>' +
      '<tbody>' +
        '<tr><th>RIP / belt</th><td class="no">—</td><td class="ok">✓</td><td class="no">—</td><td class="no">—</td><td class="no">—</td><td class="ok">✓</td></tr>' +
        '<tr><th>Capnograph</th><td class="no">—</td><td class="part">~</td><td class="ok">✓</td><td class="no">—</td><td class="no">—</td><td class="ok">✓</td></tr>' +
        '<tr><th>ECG</th><td class="no">—</td><td class="part">~</td><td class="no">—</td><td class="no">—</td><td class="ok">✓</td><td class="ok">✓</td></tr>' +
        '<tr><th>PPG</th><td class="part">~</td><td class="part">~</td><td class="no">—</td><td class="no">—</td><td class="ok">✓</td><td class="ok">✓</td></tr>' +
        '<tr><th>MRI B₀</th><td class="no">—</td><td class="ok">✓</td><td class="part">~</td><td class="ok">✓</td><td class="no">—</td><td class="ok">✓</td></tr>' +
      '</tbody></table>' +
    '</div>';

  var active = false, currentId = "narrow_sigh", cachedSim = null, cachedGas = null, cachedCard = null;

  function buildMarkup() {
    var host = $("wsArchitecture");
    if (!host || host.dataset.built) return;
    host.dataset.built = "1";
    host.innerHTML =
      '<div class="arch-head">' +
        '<div><h1>Model architecture</h1><p class="arch-sub">One 180-second simulation evaluated simultaneously across all five physiological and sensor layers.</p></div>' +
        '<label class="arch-sel"><span>Active state</span><select id="archPreset">' +
          PRESETS.map(function (p) { return '<option value="' + p.id + '">' + p.label + '</option>'; }).join("") +
        '</select></label>' +
      '</div>' +
      '<div class="arch-bands">' +
        '<!-- Band 1 -->' +
        '<section class="arch-band" aria-label="Band 1: Neural drive and rhythm">' +
          '<div class="arch-meta">' +
            '<h2>1. Neural drive &amp; rhythm</h2>' +
            '<div class="arch-tags"><code class="arch-mod">drive.py</code><span class="arch-win tone-drive">180 s</span></div>' +
            '<div class="arch-eq">' +
              '<div>P<sub>mus</sub>(t), &nbsp;g(t) ∈ [0, 1]</div>' +
              '<div>T<sub>k</sub> = μ + φ<sub>t</sub>(T<sub>k−1</sub> − μ) + ε<sub>t</sub></div>' +
              '<div>V<sub>k</sub> = V<sub>0</sub> + φ<sub>d</sub>(V<sub>k−1</sub> − V<sub>0</sub>) + ε<sub>d</sub></div>' +
              '<div>OU slow drift (τ = 50 s) · braking τ<sub>b</sub></div>' +
            '</div>' +
          '</div>' +
          '<div class="arch-diag">' + SVG_DRIVE + '</div>' +
          '<div class="arch-plots"><canvas id="archC1"></canvas></div>' +
        '</section>' +
        '<!-- Band 2 -->' +
        '<section class="arch-band" aria-label="Band 2: Lung and chest-wall mechanics">' +
          '<div class="arch-meta">' +
            '<h2>2. Lung &amp; chest-wall mechanics</h2>' +
            '<div class="arch-tags"><code class="arch-mod">mechanics.py</code><span class="arch-win tone-air">12 s</span></div>' +
            '<div class="arch-eq">' +
              '<div>P<sub>mus</sub> = R<sub>eff</sub>(V, Q)·Q + R<sub>2</sub>|Q|Q + V/C</div>' +
              '<div>V<sub>rc</sub> + V<sub>ab</sub> = V<sub>fast</sub> + V<sub>slow</sub> = V</div>' +
              '<div class="arch-note">Q: airflow (L/s) · V: volume (L)<br>R<sub>eff</sub>: linear + low-V resistance · C: compliance</div>' +
            '</div>' +
          '</div>' +
          '<div class="arch-diag">' + SVG_MECH + '</div>' +
          '<div class="arch-plots arch-grid-b2"><div class="arch-cell"><canvas id="archC2Wave"></canvas></div><div class="arch-cell"><canvas id="archC2FV"></canvas></div><div class="arch-cell"><canvas id="archC2KM"></canvas></div></div>' +
        '</section>' +
        '<!-- Band 3 -->' +
        '<section class="arch-band" aria-label="Band 3: Two-pool CO2 and cortical BOLD">' +
          '<div class="arch-meta">' +
            '<h2>3. Two-pool CO₂ &amp; BOLD</h2>' +
            '<div class="arch-tags"><code class="arch-mod">gas.py</code><span class="arch-win tone-co2">90 s</span></div>' +
            '<div class="arch-eq">' +
              '<div>Alveolar (2.8 L) ↔ Blood/tissue (18 L)</div>' +
              '<div>V<sub>A</sub>·dP<sub>A</sub>/dt = P<sub>B</sub>[g<sub>b</sub>(P<sub>v</sub>−P<sub>A</sub>) − Q̇<sub>f</sub>P<sub>A</sub>/P<sub>B</sub>]</div>' +
              '<div>BOLD(t) = CVR · h<sub>2</sub>(τ<sub>B</sub>) * ΔPaCO₂(t − Δ)</div>' +
            '</div>' +
          '</div>' +
          '<div class="arch-diag">' + SVG_GAS + '</div>' +
          '<div class="arch-plots"><canvas id="archC3"></canvas></div>' +
        '</section>' +
        '<!-- Band 4 -->' +
        '<section class="arch-band" aria-label="Band 4: Cardiorespiratory coupling">' +
          '<div class="arch-meta">' +
            '<h2>4. Cardiorespiratory coupling</h2>' +
            '<div class="arch-tags"><code class="arch-mod">sensors.py</code><span class="arch-win tone-heart">60 s + 5 s</span></div>' +
            '<div class="arch-eq">' +
              '<div>f<sub>HR</sub>(t) = f<sub>0</sub> + k<sub>RSA</sub>·Ṽ(t) + k<sub>M</sub>·m(0.1 Hz)</div>' +
              '<div>ECG(t): QRS amplitude tilt + beat clock</div>' +
              '<div>PPG(t): pulsus paradoxus + dynamic PTT</div>' +
            '</div>' +
          '</div>' +
          '<div class="arch-diag">' + SVG_CARD + '</div>' +
          '<div class="arch-plots arch-grid-b4"><div class="arch-cell"><canvas id="archC4HR"></canvas></div><div class="arch-cell"><canvas id="archC4ECG"></canvas></div></div>' +
        '</section>' +
        '<!-- Band 5 -->' +
        '<section class="arch-band" aria-label="Band 5: Forward sensors and inverse replay">' +
          '<div class="arch-meta">' +
            '<h2>5. Forward sensors &amp; replay</h2>' +
            '<div class="arch-tags"><code class="arch-mod">sensors.py / replay.py / inverse.py</code><span class="arch-win tone-alt">Native fs</span></div>' +
            '<div class="arch-eq">' +
              '<div>ŷ(t) = H[x(t)] + η(t) &nbsp;(forward hardware)</div>' +
              '<div>x̂(t), [p<sub>05</sub>, p<sub>95</sub>] &nbsp;(90% credible replay)</div>' +
              '<div class="arch-note">Demographics narrow volume, dead space, RSA and PPG priors.</div>' +
            '</div>' +
          '</div>' +
          '<div class="arch-diag">' + OBS_MATRIX + '</div>' +
          '<div class="arch-plots arch-grid-b5">' +
            '<div class="arch-cell"><canvas id="archC5a"></canvas></div>' +
            '<div class="arch-cell"><canvas id="archC5b"></canvas></div>' +
            '<div class="arch-cell"><canvas id="archC5c"></canvas></div>' +
            '<div class="arch-cell"><canvas id="archC5d"></canvas></div>' +
          '</div>' +
        '</section>' +
      '</div>';

    $("archPreset").addEventListener("change", function (e) {
      currentId = e.target.value;
      runAndDraw();
      App.updateHash();
    });
  }

  function runAndDraw() {
    var item = BY_ID[currentId] || PRESETS[0];
    if ($("archPreset")) $("archPreset").value = item.id;
    var params = Object.assign({ model: "mechanics", duration_s: 180, fs: 50, ecg_fs: 250 }, item.params);
    cachedSim = S.simulate(params);
    cachedGas = twoPoolCO2(cachedSim.flow, cachedSim.fs, cachedSim.params.dead_space_l || 0.15);
    cachedCard = cardiacSeries(cachedSim);
    drawAll();
  }

  function drawAll() {
    if (!active || !cachedSim) return;
    var sim = cachedSim, fs = sim.fs, gas = cachedGas, card = cachedCard;

    // Band 1: 180 s P_mus + breath-peak envelope
    var envT = [], envV = [];
    (sim.truth || []).forEach(function (b) {
      envT.push(0.5 * (b.start_s + b.end_s));
      envV.push(b.peak_pmus_cmh2o || 0);
    });
    var marks1 = (sim.sighWindows || []).map(function (w) { return { t: 0.5 * (w[0] + w[1]), label: "Sigh", color: T.alt[0] }; });
    drawDatasheetChart($("archC1"), {
      h: 162, t0: 0, t1: 180, xTicks: 6, includeZero: true,
      title: "Rhythm & slow-wave drive (180 s)", xLabel: "Time (s)", yLabel: "P_mus (cmH₂O)", leftColor: T.drive[0],
      legend: [
        { label: "P_mus(t)", color: T.drive[0] },
        { label: "Breath peaks", color: T.alt[0], dash: [4, 3] }
      ],
      spans: (sim.obstructiveWindows || []).map(function (w) { return [w[0], w[1], T.alt[0]]; }),
      marks: marks1,
      series: [
        { y: sim.pmus, fs: fs, color: T.drive[0], width: 1.2 },
        { t: envT, y: envV, color: T.alt[0], width: 1.5, dash: [4, 3] }
      ]
    });

    // Band 2: 12 s Airflow + P_mus, Flow-Volume loop, Konno-Mead loop
    var t2Start = 20, t2End = 32;
    var i2a = Math.round(t2Start * fs), i2b = Math.min(sim.n - 1, Math.round(t2End * fs));
    drawDatasheetChart($("archC2Wave"), {
      h: 165, t0: t2Start, t1: t2End, xOffset: t2Start, xTicks: 4, rightAxis: true, includeZero: true,
      title: "Airflow & P_mus (12 s)", xLabel: "Time (s)", yLabel: "Q (L/s)", yLabelR: "P_mus",
      leftColor: T.air[0], rightColor: T.drive[0],
      legend: [{ label: "Q", color: T.air[0] }, { label: "P_mus", color: T.drive[0] }],
      series: [
        { y: sim.flow, fs: fs, color: T.air[0], width: 1.6 },
        { y: sim.pmus, fs: fs, color: T.drive[0], width: 1.35, right: true }
      ]
    });
    drawMiniLoop($("archC2FV"), sim.volume, sim.flow, i2a, i2b, T.air[0], "Flow–Volume loop", "V above rest (L)", "Q (L/s)");
    drawMiniLoop($("archC2KM"), sim.ab, sim.rc, i2a, i2b, T.belt[0], "Konno–Mead loop", "Abdomen (L)", "Ribcage (L)");

    // Band 3: 90 s PaCO2 + delayed cortical BOLD
    var t3Start = 20, t3End = 110;
    var marks3 = (sim.sighWindows || []).filter(function (w) { return w[0] >= t3Start && w[0] <= t3End; })
      .map(function (w) { return { t: 0.5 * (w[0] + w[1]), label: "Sigh → BOLD dip", color: T.co2[0] }; });
    drawDatasheetChart($("archC3"), {
      h: 158, t0: t3Start, t1: t3End, xOffset: t3Start, xTicks: 6, rightAxis: true,
      title: "Arterial PaCO₂ and delayed cortical BOLD (90 s)", xLabel: "Time (s)",
      yLabel: "PaCO₂ (mmHg)", yLabelR: "BOLD (Δ%)", leftColor: T.co2[0], rightColor: "#8b6cc1",
      legend: [
        { label: "PaCO₂ (arterial)", color: T.co2[0] },
        { label: "Cortical BOLD", color: T.co2[0], dash: [5, 3] }
      ],
      marks: marks3,
      series: [
        { y: gas.paco2, fs: fs, color: T.co2[0], width: 1.7 },
        { y: gas.bold, fs: fs, color: T.co2[0], width: 1.5, dash: [5, 3], right: true }
      ]
    });

    // Band 4: 60 s HR + PPG envelope, and 5 s zoomed ECG QRS detail
    drawDatasheetChart($("archC4HR"), {
      h: 158, t0: 20, t1: 80, xOffset: 20, xTicks: 5, rightAxis: true,
      title: "Heart rate & PPG pulse envelope (60 s)", xLabel: "Time (s)",
      yLabel: "HR (bpm)", yLabelR: "PPG amp", leftColor: T.heart[0], rightColor: "#d96b66",
      legend: [
        { label: "HR (bpm)", color: T.heart[0] },
        { label: "PPG envelope", color: T.heart[0], dash: [4, 3] }
      ],
      series: [
        { y: card.hr, fs: fs, color: T.heart[0], width: 1.55 },
        { y: card.pwa, fs: fs, color: T.heart[0], width: 1.35, dash: [4, 3], right: true }
      ]
    });
    drawDatasheetChart($("archC4ECG"), {
      h: 158, t0: 24, t1: 29, xOffset: 24, xTicks: 5, padL: 36,
      title: "ECG QRS detail (5 s)", xLabel: "Time (s)", yLabel: "ECG", leftColor: T.heart[0],
      series: [{ t: sim.ecgTime, y: sim.ecg, color: T.heart[0], width: 1.25, noDecimate: true }]
    });

    // Band 5: Four truth-vs-sensor panels (a) AC belt, (b) Capnogram, (c) MRI slow-TR aliasing, (d) 90% replay band
    var t5a = (sim.sighWindows && sim.sighWindows.length) ? Math.max(5, sim.sighWindows[0][0] - 5) : 20;
    var vNorm = new Float64Array(sim.n), bNorm = new Float64Array(sim.n);
    var vHi = 0.01, bHi = 0.01, bMid = 0, i;
    for (i = Math.round(t5a * fs); i < Math.min(sim.n, Math.round((t5a + 16) * fs)); i++) {
      if (sim.volume[i] > vHi) vHi = sim.volume[i];
      bMid += sim.belt[i];
    }
    var cnt = Math.max(1, Math.min(sim.n, Math.round((t5a + 16) * fs)) - Math.round(t5a * fs));
    bMid /= cnt;
    for (i = Math.round(t5a * fs); i < Math.min(sim.n, Math.round((t5a + 16) * fs)); i++) {
      if (Math.abs(sim.belt[i] - bMid) > bHi) bHi = Math.abs(sim.belt[i] - bMid);
    }
    for (i = 0; i < sim.n; i++) { vNorm[i] = sim.volume[i] / vHi; bNorm[i] = 0.5 + 0.5 * (sim.belt[i] - bMid) / bHi; }
    var clipSpans = [];
    if (sim.clipped) {
      var inC = false, cs = 0;
      for (i = 0; i < sim.n; i++) {
        if (sim.clipped[i] && !inC) { inC = true; cs = i / fs; }
        else if (!sim.clipped[i] && inC) { inC = false; clipSpans.push([cs, i / fs, T.alt[0]]); }
      }
    }
    drawDatasheetChart($("archC5a"), {
      h: 152, t0: t5a, t1: t5a + 16, xOffset: t5a, xTicks: 4, padL: 34,
      title: "(a) AC belt vs true V", xLabel: "Time (s)", yLabel: "Norm.",
      legend: [{ label: "True V", color: T.ink }, { label: "AC belt", color: T.alt[0] }],
      spans: clipSpans,
      series: [
        { y: vNorm, fs: fs, color: T.ink, width: 1.2 },
        { y: bNorm, fs: fs, color: T.alt[0], width: 1.55 }
      ]
    });
    drawDatasheetChart($("archC5b"), {
      h: 152, t0: 20, t1: 36, xOffset: 20, xTicks: 4, padL: 36, includeZero: true,
      title: "(b) Capnogram (Phase III)", xLabel: "Time (s)", yLabel: "mmHg", leftColor: T.co2[0],
      series: [{ y: sim.capno, fs: fs, color: T.co2[0], width: 1.5 }]
    });
    drawDatasheetChart($("archC5c"), {
      h: 152, t0: 20, t1: 50, xOffset: 20, xTicks: 4, padL: 36,
      title: "(c) MRI B₀ (TR = 2 s)", xLabel: "Time (s)", yLabel: "PE (mm)", leftColor: T.air[0],
      legend: [{ label: "Sub-TR", color: T.air[0] }, { label: "Vol", color: T.alt[0], dots: true }],
      series: [
        { t: sim.mriSubTime, y: sim.mriSub, color: T.air[0], width: 1.3 },
        { t: sim.mriVolTime, y: sim.mriVol, color: T.alt[0], dots: true }
      ]
    });
    var rep = replayBand(sim, t5a, 24);
    drawDatasheetChart($("archC5d"), {
      h: 152, t0: 0, t1: 24, xTicks: 4, padL: 36, includeZero: true,
      title: "(d) Inverse replay (90%)", xLabel: "Time (s)", yLabel: "V (L)",
      legend: [{ label: "True", color: T.ink }, { label: "90%", color: T.alt[0], band: true }],
      band: { t: rep.t, lo: rep.p05, hi: rep.p95, color: T.alt[0] },
      series: [
        { t: rep.t, y: rep.med, color: T.alt[0], width: 1.35 },
        { t: rep.t, y: rep.truth, color: T.ink, width: 1.2 }
      ]
    });
  }

  App.register("architecture", {
    title: "Architecture",
    activate: function (params) {
      buildMarkup();
      active = true;
      if (params.preset && BY_ID[params.preset]) currentId = params.preset;
      runAndDraw();
    },
    deactivate: function () { active = false; },
    resize: function () { drawAll(); },
    hash: function () { return { preset: currentId }; }
  });
})(window);
