/*
 * Architecture workspace: live five-layer signal flow driven directly by Lab settings.
 * Runs BreathLive + stateful two-pool CO2/BOLD in real time so every slider change,
 * preset switch, sigh, breath hold, or apnoea cascades visibly down all five layers.
 */
(function (root) {
  "use strict";
  var App = root.Phrenic, S = root.BreathSim, Live = root.BreathLive, C = root.PhrenicCatalog;
  var T = root.PhrenicTheme, PL = root.PhrenicPlot;
  function $(id) { return document.getElementById(id); }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  // Stateful two-pool CO2 + delayed cortical BOLD (mirrors phrenic/gas.py)
  function LiveGas(fs, keepS) {
    this.fs = fs; this.dt = 1 / fs; this.cap = Math.ceil(fs * keepS);
    this.paco2 = new Float64Array(this.cap); this.bold = new Float64Array(this.cap);
    this.n = 0; this.inspVol = 0; this.pa = 40.0; this.pv = 46.0; this.vco2 = 0.0046;
    this.yArt = 40.0; this.z1 = 0; this.z2 = 0; this.basePa = 40.0;
    this.shift = Math.max(1, Math.round(5.0 * fs)); this.vaEma = 0.082; this.calibrated = false;
  }
  LiveGas.prototype.stepSample = function (q, deadSpaceL) {
    var dt = this.dt, pbDry = 713.0, beta = 0.0040, vAlv = 2.8, vStore = 18.0;
    var gBlood = (5.0 / 60.0) * beta, qf = 0;
    if (q > 0) {
      var next = this.inspVol + q * dt;
      if (next > deadSpaceL) qf = Math.min(q, (next - Math.max(this.inspVol, deadSpaceL)) / dt);
      this.inspVol = next;
    } else if (q < -1e-4) { this.inspVol = 0; }
    var aVa = Math.exp(-dt / 45);
    this.vaEma = aVa * this.vaEma + (1 - aVa) * qf;
    if (!this.calibrated && this.n === Math.round(25 * this.fs)) {
      var va0 = Math.max(0.02, this.vaEma);
      this.vco2 = va0 * (40.0 / pbDry); this.pa = 40.0; this.pv = this.pa + this.vco2 / gBlood;
      this.yArt = 40.0; this.calibrated = true;
    }
    var invVa = pbDry / vAlv, invVs = 1 / (vStore * beta);
    var sub = Math.max(1, Math.ceil(dt / 0.02)), h = dt / sub;
    for (var s = 0; s < sub; s++) {
      var flux = gBlood * (this.pv - this.pa);
      this.pa = Math.max(12, this.pa + h * invVa * (flux - qf * (this.pa / pbDry)));
      this.pv = Math.max(18, this.pv + h * invVs * (this.vco2 - flux));
    }
    var aArt = Math.exp(-dt / 1.5);
    this.yArt = aArt * this.yArt + (1 - aArt) * this.pa;
    var k = this.n % this.cap;
    this.paco2[k] = this.yArt;
    var prevIdx = this.n >= this.shift ? (this.n - this.shift) % this.cap : k;
    var dPa = this.paco2[prevIdx] - this.basePa;
    var aB = Math.exp(-dt / 3.5);
    this.z1 = aB * this.z1 + (1 - aB) * dPa;
    this.z2 = aB * this.z2 + (1 - aB) * this.z1;
    this.bold[k] = 0.45 * this.z2;
    this.n++;
  };
  LiveGas.prototype.catchUp = function (stream) {
    var ds = stream.p.dead_space_l || 0.15;
    while (this.n < stream.n) this.stepSample(stream.flow.get(this.n), ds);
  };
  LiveGas.prototype.slice = function (iStart, iEnd) {
    var n = Math.max(0, iEnd - iStart + 1), pa = new Float64Array(n), bo = new Float64Array(n);
    for (var i = 0; i < n; i++) { var idx = (iStart + i) % this.cap; pa[i] = this.paco2[idx]; bo[i] = this.bold[idx]; }
    return { paco2: pa, bold: bo };
  };

  function cardiacSeries(win) {
    var beats = win.beats || [], n = win.n, fs = win.fs;
    var hr = new Float64Array(n), pwa = new Float64Array(n);
    var tMid = [], hrPts = [], pwaT = [], pwaY = [], i, k;
    for (i = 1; i < beats.length; i++) {
      var rr = beats[i] - beats[i - 1];
      if (rr > 0.3 && rr < 2.2) { tMid.push(0.5 * (beats[i] + beats[i - 1])); hrPts.push(60 / rr); }
    }
    var ppg = win.ppg;
    for (i = 0; i < beats.length; i++) {
      var c = Math.round(beats[i] * fs);
      if (c < 0 || c >= n) continue;
      var lo = Math.max(0, c - Math.round(0.15 * fs)), hi = Math.min(n - 1, c + Math.round(0.45 * fs));
      var mn = Infinity, mx = -Infinity;
      for (k = lo; k <= hi; k++) { if (ppg[k] < mn) mn = ppg[k]; if (ppg[k] > mx) mx = ppg[k]; }
      if (isFinite(mn) && isFinite(mx)) { pwaT.push(beats[i]); pwaY.push(mx - mn); }
    }
    function interp(ptsT, ptsY, out, fallback) {
      if (!ptsT.length) { out.fill(fallback); return; }
      var j = 0;
      for (var m = 0; m < n; m++) {
        var t = m / fs;
        while (j + 1 < ptsT.length && ptsT[j + 1] < t) j++;
        if (t <= ptsT[0]) out[m] = ptsY[0];
        else if (j + 1 >= ptsT.length) out[m] = ptsY[ptsY.length - 1];
        else { var u = (t - ptsT[j]) / Math.max(1e-6, ptsT[j + 1] - ptsT[j]); out[m] = ptsY[j] + u * (ptsY[j + 1] - ptsY[j]); }
      }
    }
    interp(tMid, hrPts, hr, win.params.heart_rate_bpm || 68);
    interp(pwaT, pwaY, pwa, 1.0);
    return { hr: hr, pwa: pwa };
  }

  var REPLAY_DRAWS = (function () {
    var rng = S._internal.makeRng(17), out = [];
    for (var d = 0; d < 24; d++) {
      out.push({ scale: Math.exp(rng.normal() * 0.15), lagS: rng.normal() * 0.12, offFrac: rng.normal() * 0.03,
        ph: rng.uniform() * 6.283, nf: 0.18 + rng.uniform() * 0.24, clipGain: 0.18 * rng.normal() });
    }
    return out;
  })();

  function liveReplayBand(win, t0, t1) {
    var fs = win.fs, i0 = Math.max(0, Math.floor(t0 * fs)), i1 = Math.min(win.n - 1, Math.ceil(t1 * fs));
    var len = Math.max(2, i1 - i0 + 1), tAbs0 = (win.labelOffset || 0) + i0 / fs;
    var times = new Float64Array(len), truth = new Float64Array(len);
    var med = new Float64Array(len), p05 = new Float64Array(len), p95 = new Float64Array(len);
    var vmin = Infinity, vmax = -Infinity, i, d;
    for (i = 0; i < len; i++) { var v = win.volume[i0 + i]; times[i] = i0 / fs + i / fs; truth[i] = v; if (v < vmin) vmin = v; if (v > vmax) vmax = v; }
    var vRange = Math.max(0.15, vmax - vmin), nD = REPLAY_DRAWS.length, col = new Float64Array(nD);
    for (i = 0; i < len; i++) {
      var tAbs = tAbs0 + i / fs;
      for (d = 0; d < nD; d++) {
        var dr = REPLAY_DRAWS[d], src = clamp(i0 + i + Math.round(dr.lagS * fs), 0, win.n - 1);
        var cl = win.clipped && win.clipped[src] ? dr.clipGain * vRange : 0;
        col[d] = Math.max(0, win.volume[src] * dr.scale + dr.offFrac * vRange + 0.04 * vRange * Math.sin(6.283 * dr.nf * tAbs + dr.ph) + cl);
      }
      col.sort(); p05[i] = col[1]; med[i] = 0.5 * (col[11] + col[12]); p95[i] = col[22];
    }
    return { t: times, truth: truth, med: med, p05: p05, p95: p95 };
  }

  function drawChart(cv, o, steadyStore) {
    if (!cv || !cv.parentElement) return;
    var w = Math.max(200, Math.round(cv.parentElement.clientWidth || 360)), h = o.h || 170;
    var ctx = PL.setup(cv, w, h);
    var padR = o.rightAxis ? 46 : 12, padL = o.padL || 44, padB = 28;
    ctx.font = "600 12px " + T.sans;
    var titleW = o.title ? ctx.measureText(o.title).width : 0;
    ctx.font = "11px " + T.sans;
    var legW = 0;
    if (o.legend && o.legend.length) o.legend.forEach(function (lg) { legW += ctx.measureText(lg.label).width + 26; });
    var twoLineHead = !!(o.title && legW && (titleW + legW + 14 > (w - padR - padL)));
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
      var m = (hi - lo) * 0.12; return [lo - m, hi + m];
    }
    var leftSeries = o.series.filter(function (s) { return !s.right; });
    var rightSeries = o.series.filter(function (s) { return s.right; });
    var lr = o.yLim || rangeOf(leftSeries);
    var rr = rightSeries.length ? (o.yLimR || rangeOf(rightSeries)) : null;
    if (steadyStore && o.steadyKey) {
      lr = PL.steady(steadyStore, o.steadyKey + "_L", lr);
      if (rr) rr = PL.steady(steadyStore, o.steadyKey + "_R", rr);
    }
    function YL(v) { return box.b - (v - lr[0]) / Math.max(1e-6, lr[1] - lr[0]) * (box.b - box.t); }
    function YR(v) { return box.b - (v - rr[0]) / Math.max(1e-6, rr[1] - rr[0]) * (box.b - box.t); }

    ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, w, h);
    ctx.font = "600 12px " + T.sans; ctx.fillStyle = T.ink; ctx.textAlign = "left";
    if (o.title) ctx.fillText(o.title, box.l, 13);

    if (o.legend && o.legend.length) {
      ctx.font = "11px " + T.sans;
      var ly = twoLineHead ? 27 : 13, rx = twoLineHead ? box.l : box.r;
      if (twoLineHead) {
        for (var lf = 0; lf < o.legend.length; lf++) {
          var lgf = o.legend[lf];
          if (lgf.band) { ctx.fillStyle = lgf.color; ctx.globalAlpha = 0.25; ctx.fillRect(rx, ly - 8, 12, 8); ctx.globalAlpha = 1; }
          else if (lgf.dots) { ctx.fillStyle = lgf.color; ctx.beginPath(); ctx.arc(rx + 6, ly - 4, 2.6, 0, 6.283); ctx.fill(); }
          else { ctx.strokeStyle = lgf.color; ctx.lineWidth = 1.6; ctx.setLineDash(lgf.dash || []); ctx.beginPath(); ctx.moveTo(rx, ly - 4); ctx.lineTo(rx + 12, ly - 4); ctx.stroke(); ctx.setLineDash([]); }
          rx += 16; ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lgf.label, rx, ly);
          rx += ctx.measureText(lgf.label).width + 10;
        }
      } else {
        for (var li = o.legend.length - 1; li >= 0; li--) {
          var lg = o.legend[li], tw = ctx.measureText(lg.label).width;
          rx -= tw; ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lg.label, rx, 13); rx -= 18;
          if (lg.band) { ctx.fillStyle = lg.color; ctx.globalAlpha = 0.25; ctx.fillRect(rx, 5, 14, 8); ctx.globalAlpha = 1; }
          else if (lg.dots) { ctx.fillStyle = lg.color; ctx.beginPath(); ctx.arc(rx + 7, 9, 2.8, 0, 6.283); ctx.fill(); }
          else { ctx.strokeStyle = lg.color; ctx.lineWidth = 1.6; ctx.setLineDash(lg.dash || []); ctx.beginPath(); ctx.moveTo(rx, 9); ctx.lineTo(rx + 14, 9); ctx.stroke(); ctx.setLineDash([]); }
          rx -= 10;
        }
      }
    }

    var off = o.labelOffset || 0, stepX = PL.timeStep(t1 - t0);
    var yt = PL.niceTicks(lr[0], lr[1], 4), ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    ctx.font = "10.5px " + T.sans;
    for (var s = Math.ceil((t0 + off) / stepX - 1e-9) * stepX; s <= t1 + off + 1e-9; s += stepX) {
      var px = Math.round(X(s - off)) + 0.5;
      if (px < box.l - 1 || px > box.r + 1) continue;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(px, box.t); ctx.lineTo(px, box.b); ctx.stroke();
      if (px > box.l + 10 && px < box.r - 10) { ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(String(+s.toFixed(1)), px, box.b + 13); }
    }
    yt.forEach(function (v) {
      var py = Math.round(YL(v)) + 0.5;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      ctx.fillStyle = o.leftColor || T.muted; ctx.textAlign = "right"; ctx.fillText(PL.tickText(v, ys), box.l - 5, py + 3.5);
    });
    if (rr) {
      var ytr = PL.niceTicks(rr[0], rr[1], 4), ysr = ytr.length > 1 ? ytr[1] - ytr[0] : 1;
      ytr.forEach(function (v) { var py = Math.round(YR(v)) + 0.5; ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "left"; ctx.fillText(PL.tickText(v, ysr), box.r + 5, py + 3.5); });
    }
    ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(box.l + 0.5, box.t); ctx.lineTo(box.l + 0.5, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    if (rr) { ctx.beginPath(); ctx.moveTo(box.r + 0.5, box.t); ctx.lineTo(box.r + 0.5, box.b + 0.5); ctx.stroke(); }
    if (o.xLabel) { ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(o.xLabel, (box.l + box.r) / 2, h - 4); }
    if (o.yLabel) { ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.fillStyle = o.leftColor || T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
    if (o.yLabelR && rr) { ctx.save(); ctx.translate(w - 9, (box.t + box.b) / 2); ctx.rotate(Math.PI / 2); ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabelR, 0, 0); ctx.restore(); }

    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    if (o.spans) {
      o.spans.forEach(function (sp) {
        if (sp[1] < t0 || sp[0] > t1) return;
        var sx0 = X(Math.max(t0, sp[0])), sx1 = X(Math.min(t1, sp[1]));
        ctx.fillStyle = sp[2] || T.alt[0]; ctx.globalAlpha = 0.13;
        ctx.fillRect(sx0, box.t, Math.max(2, sx1 - sx0), box.b - box.t); ctx.globalAlpha = 1;
        if (sp[3] && sx1 - sx0 > 18) { ctx.font = "600 10px " + T.sans; ctx.fillStyle = sp[2] || T.muted; ctx.textAlign = "left"; ctx.fillText(sp[3], sx0 + 3, box.t + 11); }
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
        for (var i = 0; i < s.y.length; i++) { var tx = s.t ? s.t[i] : (i / s.fs); if (tx < t0 || tx > t1) continue; ctx.beginPath(); ctx.arc(X(tx), Yf(s.y[i]), 2.6, 0, 6.283); ctx.fill(); }
        return;
      }
      var iStart = s.t ? Math.max(0, PL.firstAt(s.t, t0) - 1) : Math.max(0, Math.floor(t0 * s.fs));
      var iEnd = s.t ? Math.min(s.t.length - 1, PL.firstAt(s.t, t1) + 1) : Math.min(s.y.length - 1, Math.ceil(t1 * s.fs));
      var visN = Math.max(1, iEnd - iStart);
      var step = s.noDecimate ? 1 : Math.max(1, Math.floor(visN / Math.max(600, (box.r - box.l) * 2.5)));
      ctx.beginPath(); var started = false;
      for (var i = iStart; i <= iEnd; i += step) {
        var tx = s.t ? s.t[i] : (i / s.fs); if (tx < t0 - 0.5 || tx > t1 + 0.5) continue;
        var v = s.y[i]; if (!isFinite(v)) { started = false; continue; }
        if (!started) { ctx.moveTo(X(tx), Yf(v)); started = true; } else ctx.lineTo(X(tx), Yf(v));
      }
      ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.5; ctx.setLineDash(s.dash || []); ctx.stroke(); ctx.setLineDash([]);
    });
    ctx.restore();
  }

  var SVG_DRIVE =
    '<svg class="arch-svg" viewBox="0 0 320 108" role="img" aria-label="Neural pacemaker, AR(1) and OU drift, and glottic gate">' +
      '<defs><marker id="ar-gold" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#c98a18"/></marker></defs>' +
      '<rect x="6" y="16" width="98" height="44" fill="#fffdf7" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="55" y="34" text-anchor="middle" font-size="10" font-weight="600" fill="#0b1e33">AR(1) + OU drift</text>' +
      '<text x="55" y="48" text-anchor="middle" font-size="9" fill="#586577">\u03c6_t, \u03c6_d, \u03c4 = 50 s</text>' +
      '<circle cx="132" cy="38" r="10" fill="#fff" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="132" y="42" text-anchor="middle" font-size="12" fill="#0b1e33">+</text>' +
      '<line x1="104" y1="38" x2="121" y2="38" stroke="#c98a18" stroke-width="1.2" marker-end="url(#ar-gold)"/>' +
      '<rect x="160" y="16" width="102" height="44" fill="#fffdf7" stroke="#c98a18" stroke-width="1.2"/>' +
      '<text x="211" y="34" text-anchor="middle" font-size="10" font-weight="600" fill="#0b1e33">Glottic gate g(t)</text>' +
      '<text x="211" y="48" text-anchor="middle" font-size="9" fill="#586577">holds \u00b7 swallows \u00b7 OSA</text>' +
      '<line x1="142" y1="38" x2="159" y2="38" stroke="#c98a18" stroke-width="1.2" marker-end="url(#ar-gold)"/>' +
      '<line x1="262" y1="38" x2="310" y2="38" stroke="#c98a18" stroke-width="1.4" marker-end="url(#ar-gold)"/>' +
      '<text x="288" y="30" text-anchor="middle" font-size="10" font-weight="600" fill="#c98a18">P_mus</text>' +
      '<path d="M211,60 L211,86 L55,86 L55,61" fill="none" stroke="#c98a18" stroke-width="1" stroke-dasharray="3,2" marker-end="url(#ar-gold)"/>' +
      '<text x="133" y="100" text-anchor="middle" font-size="9.5" fill="#586577">Post-sigh recovery &amp; breath-to-breath persistence</text>' +
    '</svg>';

  var SVG_MECH =
    '<svg class="arch-svg" viewBox="0 0 320 122" role="img" aria-label="Two-unit Rohrer-RC lung and Konno-Mead chest wall">' +
      '<defs><marker id="ar-air" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#007a70"/></marker></defs>' +
      '<text x="18" y="50" text-anchor="middle" font-size="10" font-weight="600" fill="#c98a18">P_mus</text>' +
      '<line x1="38" y1="46" x2="62" y2="46" stroke="#0b1e33" stroke-width="1.2"/>' +
      '<line x1="62" y1="20" x2="62" y2="72" stroke="#0b1e33" stroke-width="1.2"/>' +
      '<line x1="62" y1="20" x2="84" y2="20" stroke="#007a70" stroke-width="1.2"/>' +
      '<rect x="84" y="10" width="52" height="20" fill="#f0faf8" stroke="#007a70" stroke-width="1.1"/>' +
      '<text x="110" y="24" text-anchor="middle" font-size="9.5" fill="#0b1e33">R_fast</text>' +
      '<line x1="136" y1="20" x2="162" y2="20" stroke="#007a70" stroke-width="1.2"/>' +
      '<line x1="162" y1="10" x2="162" y2="30" stroke="#007a70" stroke-width="1.6"/>' +
      '<line x1="169" y1="10" x2="169" y2="30" stroke="#007a70" stroke-width="1.6"/>' +
      '<text x="166" y="8" text-anchor="middle" font-size="8.5" fill="#586577">C/2</text>' +
      '<line x1="169" y1="20" x2="210" y2="20" stroke="#007a70" stroke-width="1.2" marker-end="url(#ar-air)"/>' +
      '<text x="246" y="24" text-anchor="middle" font-size="10" font-weight="600" fill="#007a70">V_fast, Q_f</text>' +
      '<line x1="62" y1="72" x2="84" y2="72" stroke="#c8501c" stroke-width="1.2"/>' +
      '<rect x="84" y="62" width="52" height="20" fill="#fff5f0" stroke="#c8501c" stroke-width="1.1"/>' +
      '<text x="110" y="76" text-anchor="middle" font-size="9.5" fill="#0b1e33">R_slow</text>' +
      '<line x1="136" y1="72" x2="162" y2="72" stroke="#c8501c" stroke-width="1.2"/>' +
      '<line x1="162" y1="62" x2="162" y2="82" stroke="#c8501c" stroke-width="1.6"/>' +
      '<line x1="169" y1="62" x2="169" y2="82" stroke="#c8501c" stroke-width="1.6"/>' +
      '<text x="166" y="58" text-anchor="middle" font-size="8.5" fill="#586577">C/2</text>' +
      '<line x1="169" y1="72" x2="210" y2="72" stroke="#c8501c" stroke-width="1.2"/>' +
      '<text x="246" y="76" text-anchor="middle" font-size="10" font-weight="600" fill="#c8501c">V_slow, Q_s</text>' +
      '<rect x="62" y="94" width="218" height="22" fill="#f4f8fc" stroke="#2b5d8a" stroke-width="1.1"/>' +
      '<text x="171" y="108" text-anchor="middle" font-size="9.5" font-weight="600" fill="#2b5d8a">Konno\u2013Mead chest wall: V_rc + V_ab = V</text>' +
    '</svg>';

  var SVG_GAS =
    '<svg class="arch-svg" viewBox="0 0 320 92" role="img" aria-label="Two-pool alveolar and blood CO2 driving cortical BOLD">' +
      '<defs><marker id="ar-co2" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#6d4c9f"/></marker></defs>' +
      '<rect x="8" y="14" width="88" height="50" fill="#f8f5fc" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="52" y="34" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">Alveolar</text>' +
      '<text x="52" y="49" text-anchor="middle" font-size="9.5" fill="#6d4c9f">P_A CO\u2082 (2.8 L)</text>' +
      '<line x1="96" y1="30" x2="128" y2="30" stroke="#6d4c9f" stroke-width="1.2" marker-end="url(#ar-co2)"/>' +
      '<line x1="128" y1="48" x2="96" y2="48" stroke="#6d4c9f" stroke-width="1.2" marker-end="url(#ar-co2)"/>' +
      '<rect x="129" y="14" width="88" height="50" fill="#f8f5fc" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="173" y="34" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">Blood / tissue</text>' +
      '<text x="173" y="49" text-anchor="middle" font-size="9.5" fill="#6d4c9f">P_a CO\u2082 (18 L)</text>' +
      '<line x1="217" y1="39" x2="244" y2="39" stroke="#6d4c9f" stroke-width="1.2" stroke-dasharray="3,2" marker-end="url(#ar-co2)"/>' +
      '<rect x="246" y="14" width="66" height="50" fill="#ede6f7" stroke="#6d4c9f" stroke-width="1.2"/>' +
      '<text x="279" y="35" text-anchor="middle" font-size="10.5" font-weight="600" fill="#6d4c9f">BOLD</text>' +
      '<text x="279" y="49" text-anchor="middle" font-size="9" fill="#586577">\u0394 5\u201315 s</text>' +
      '<text x="160" y="82" text-anchor="middle" font-size="9.5" fill="#586577">Fresh alveolar flow beyond V_D \u2192 PaCO\u2082 \u2192 CVR</text>' +
    '</svg>';

  var SVG_CARD =
    '<svg class="arch-svg" viewBox="0 0 320 92" role="img" aria-label="Shared cardiac beat clock combining RSA and Mayer waves">' +
      '<defs><marker id="ar-hr" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#b8322c"/></marker></defs>' +
      '<text x="8" y="28" font-size="9.5" fill="#007a70">V(t) \u00b7 RSA</text>' +
      '<text x="8" y="60" font-size="9.5" fill="#586577">Mayer (~0.1 Hz)</text>' +
      '<line x1="82" y1="25" x2="112" y2="38" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<line x1="82" y1="57" x2="112" y2="44" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<circle cx="122" cy="41" r="10" fill="#fff5f5" stroke="#b8322c" stroke-width="1.2"/>' +
      '<text x="122" y="45" text-anchor="middle" font-size="12" font-weight="600" fill="#b8322c">\u03a3</text>' +
      '<line x1="132" y1="41" x2="154" y2="41" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<rect x="156" y="25" width="60" height="32" fill="#fff5f5" stroke="#b8322c" stroke-width="1.2"/>' +
      '<text x="186" y="45" text-anchor="middle" font-size="10.5" font-weight="600" fill="#0b1e33">f_HR(t)</text>' +
      '<path d="M216,35 L236,35 L236,22 L252,22" fill="none" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<path d="M216,47 L236,47 L236,60 L252,60" fill="none" stroke="#b8322c" stroke-width="1.2" marker-end="url(#ar-hr)"/>' +
      '<rect x="254" y="10" width="56" height="24" fill="#fff" stroke="#b8322c" stroke-width="1.1"/>' +
      '<text x="282" y="25" text-anchor="middle" font-size="10" font-weight="600" fill="#b8322c">ECG(t)</text>' +
      '<rect x="254" y="48" width="56" height="24" fill="#fff" stroke="#b8322c" stroke-width="1.1"/>' +
      '<text x="282" y="63" text-anchor="middle" font-size="10" font-weight="600" fill="#b8322c">PPG(t)</text>' +
      '<text x="160" y="84" text-anchor="middle" font-size="9.5" fill="#586577">Shared beat train with QRS tilt, pulsus paradoxus &amp; dynamic PTT</text>' +
    '</svg>';

  var OBS_MATRIX =
    '<div class="arch-obs">' +
      '<div class="arch-obs-title">Sensor observability</div>' +
      '<table><thead><tr><th>Sensor</th><th>P_mus</th><th>V / Q</th><th>PaCO\u2082</th><th>BOLD</th><th>HR</th><th>Artefact</th></tr></thead>' +
      '<tbody>' +
        '<tr><th>RIP / belt</th><td class="no">\u2014</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>Capnograph</th><td class="no">\u2014</td><td class="part">~</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>ECG</th><td class="no">\u2014</td><td class="part">~</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>PPG</th><td class="part">~</td><td class="part">~</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>MRI B\u2080</th><td class="no">\u2014</td><td class="ok">\u2713</td><td class="part">~</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
      '</tbody></table>' +
    '</div>';

  var active = false, paused = false, speed = 1, stream = null, gas = null;
  var liveClock = 0, lastTs = null, lastDraw = 0, dirty = true, ranges = {};

  function getLabParams() {
    var base = root.PhrenicLab ? root.PhrenicLab.liveParams() : C.liveParams("quiet_rest");
    return Object.assign({}, base, { fs: 50 });
  }
  function startStream() {
    var p = getLabParams();
    stream = new Live(p);
    gas = new LiveGas(p.fs, 150);
    liveClock = 115; stream.advanceTo(liveClock); gas.catchUp(stream);
    lastTs = null; lastDraw = 0; dirty = true; ranges = {};
  }
  function syncFromLab() {
    var p = getLabParams();
    if (!stream || stream.seed !== p.seed) startStream(); else stream.p = p;
    if ($("archPreset") && root.PhrenicLab) {
      var m = root.PhrenicLab.meta();
      $("archPreset").value = m.activePreset;
      $("archLabBadge").textContent = "Synced to Lab: " + m.label;
    }
    updateParamPanels(p, null); dirty = true;
  }
  function setText(id, val) { var el = $(id); if (el) el.textContent = val; }

  function updateParamPanels(p, snap) {
    setText("apRate", f1(p.rate_bpm, 1) + " /min");
    setText("apVt", p.peak_pmus_cmh2o !== null && p.peak_pmus_cmh2o !== undefined ? f1(p.peak_pmus_cmh2o, 1) + " cmH\u2082O" : f1(p.vt_l, 2) + " L");
    setText("apDuty", f1(p.duty_cycle, 2));
    setText("apAr1", f1(p.ar1_phi || 0, 2));
    setText("apR1", f1(p.resistance_cmh2o_s_l, 1) + " cmH\u2082O\u00b7s/L");
    setText("apC", f1(p.compliance_l_cmh2o, 2) + " L/cmH\u2082O");
    setText("apHet", f1(p.ventilation_heterogeneity || 0, 2));
    setText("apRc", Math.round((p.rc_fraction || 0.4) * 100) + "% / " + f1(p.rc_ab_lag_s || 0, 2) + " s");
    setText("apVd", f1(p.dead_space_l || 0.15, 2) + " L");
    setText("apHr0", f1(p.heart_rate_bpm, 0) + " bpm");
    setText("apRsa", f1(p.rsa_amp_bpm, 1) + " bpm");
    setText("apMayer", f1(p.mayer_amp_bpm, 1) + " bpm");
    setText("apQrs", Math.round((p.qrs_mod_depth || 0) * 100) + "%");
    setText("apHp", f1(p.ac_highpass_hz, 3) + " Hz");
    setText("apClip", p.belt_clip_quantile ? "top " + Math.round((1 - p.belt_clip_quantile) * 100) + "%" : "off");
    setText("apTr", f1(p.mri_tr_s, 2) + " s (" + (p.mri_shots_per_tr || 8) + " shots)");
    setText("apCapD", f1(p.capno_delay_s || 0, 1) + " s");
    if (snap) {
      setText("alPmus", f1(snap.pmus, 1) + " cmH\u2082O");
      setText("alFlow", (snap.flow >= 0 ? "+" : "") + f1(snap.flow, 2) + " L/s");
      setText("alVol", f1(snap.vol, 2) + " L");
      setText("alPaco2", f1(snap.paco2, 1) + " mmHg");
      setText("alBold", (snap.bold >= 0 ? "+" : "") + f1(snap.bold, 2) + "%");
      setText("alHr", f1(snap.hr, 1) + " bpm");
      setText("alClipNow", snap.clipped ? "CLIPPING" : "within rail");
      var clEl = $("alClipNow"); if (clEl) clEl.classList.toggle("warn", !!snap.clipped);
    }
  }

  function buildMarkup() {
    var host = $("wsArchitecture");
    if (!host || host.dataset.built) return;
    host.dataset.built = "1";
    host.innerHTML =
      '<div class="arch-head">' +
        '<div class="arch-title"><h1>Model architecture</h1><p class="arch-sub">Live five-layer cascade fed directly from your Lab settings. Edit sliders in Lab or inject an event to watch it travel downstream.</p></div>' +
        '<div class="arch-controls">' +
          '<label class="arch-sel"><span>Preset</span><select id="archPreset">' + C.presetOptions() + '<option value="custom" disabled>Custom (from Lab)</option></select></label>' +
          '<button type="button" class="btn sm" id="archEditLab">Edit in Lab \u2192</button>' +
          '<button type="button" class="btn sm" id="archPause">Pause</button>' +
          '<select id="archSpeed" aria-label="Playback speed"><option value="0.5">0.5\u00d7</option><option value="1" selected>1\u00d7</option><option value="2">2\u00d7</option></select>' +
        '</div>' +
      '</div>' +
      '<div class="arch-bar">' +
        '<span class="arch-badge" id="archLabBadge">Synced to Lab</span>' +
        '<div class="arch-triggers" role="group" aria-label="Inject live event">' +
          '<span class="arch-trig-lbl">Inject live event:</span>' +
          '<button type="button" class="chip-btn" data-aev="sigh">Sigh</button>' +
          '<button type="button" class="chip-btn" data-aev="hold">6 s hold</button>' +
          '<button type="button" class="chip-btn" data-aev="obstruct">Obstructive apnoea</button>' +
          '<button type="button" class="chip-btn" data-aev="loose">Loose strap</button>' +
        '</div>' +
      '</div>' +
      '<div class="arch-flow">' +
        '<section class="arch-layer tone-drive" aria-label="Layer 1: Neural drive and rhythm">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>1. Neural drive &amp; rhythm</h2><div class="arch-tags"><code class="arch-mod">drive.py</code><span class="arch-win tone-drive">90 s live</span></div></div>' +
            '<div class="arch-eq"><div>P<sub>mus</sub>(t), &nbsp;g(t) \u2208 [0, 1]</div><div>T<sub>k</sub> = \u03bc + \u03c6<sub>t</sub>(T<sub>k\u22121</sub> \u2212 \u03bc) + \u03b5<sub>t</sub> &nbsp;\u00b7&nbsp; OU drift (\u03c4 = 50 s)</div></div>' +
            '<dl class="arch-kv"><div><dt>Rate</dt><dd id="apRate">\u2013</dd></div><div><dt>Target Vt / P</dt><dd id="apVt">\u2013</dd></div><div><dt>Duty Ti/Ttot</dt><dd id="apDuty">\u2013</dd></div><div><dt>AR(1) \u03c6</dt><dd id="apAr1">\u2013</dd></div><div class="live-val full"><dt>Live P_mus</dt><dd id="alPmus">\u2013</dd></div></dl>' +
            '<div class="arch-diag">' + SVG_DRIVE + '</div>' +
          '</div>' +
          '<div class="arch-stage"><canvas id="archC1"></canvas></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Phrenic pressure P<sub>mus</sub>(t) &amp; glottic gate g(t)</span></div>' +
        '<section class="arch-layer tone-air" aria-label="Layer 2: Lung and chest-wall mechanics">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>2. Lung &amp; chest-wall mechanics</h2><div class="arch-tags"><code class="arch-mod">mechanics.py</code><span class="arch-win tone-air">12 s live</span></div></div>' +
            '<div class="arch-eq"><div>P<sub>mus</sub> = R<sub>eff</sub>(V, Q)\u00b7Q + R<sub>2</sub>|Q|Q + V/C</div><div>V<sub>rc</sub> + V<sub>ab</sub> = V<sub>fast</sub> + V<sub>slow</sub> = V</div></div>' +
            '<dl class="arch-kv"><div><dt>Resistance R\u2081</dt><dd id="apR1">\u2013</dd></div><div><dt>Compliance C</dt><dd id="apC">\u2013</dd></div><div><dt>Heterogeneity</dt><dd id="apHet">\u2013</dd></div><div><dt>RC share / lag</dt><dd id="apRc">\u2013</dd></div><div class="live-val"><dt>Live airflow Q</dt><dd id="alFlow">\u2013</dd></div><div class="live-val"><dt>Live volume V</dt><dd id="alVol">\u2013</dd></div></dl>' +
            '<div class="arch-diag">' + SVG_MECH + '</div>' +
          '</div>' +
          '<div class="arch-stage arch-stage-b2"><div class="arch-cell"><canvas id="archC2Wave"></canvas></div><div class="arch-loops-pair"><div class="arch-cell"><canvas id="archC2FV"></canvas></div><div class="arch-cell"><canvas id="archC2KM"></canvas></div></div></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Airflow Q(t), fresh alveolar ventilation &amp; lung volume V(t)</span></div>' +
        '<section class="arch-layer tone-co2" aria-label="Layer 3: Two-pool CO2 and cortical BOLD">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>3. Two-pool CO\u2082 &amp; BOLD</h2><div class="arch-tags"><code class="arch-mod">gas.py</code><span class="arch-win tone-co2">90 s live</span></div></div>' +
            '<div class="arch-eq"><div>V<sub>A</sub>\u00b7dP<sub>A</sub>/dt = P<sub>B</sub>[g<sub>b</sub>(P<sub>v</sub>\u2212P<sub>A</sub>) \u2212 Q\u0307<sub>f</sub>P<sub>A</sub>/P<sub>B</sub>]</div><div>BOLD(t) = CVR \u00b7 h<sub>2</sub>(\u03c4<sub>B</sub>) * \u0394PaCO<sub>2</sub>(t \u2212 \u0394)</div></div>' +
            '<dl class="arch-kv"><div><dt>Dead space V_D</dt><dd id="apVd">\u2013</dd></div><div><dt>Pools (V_A / V_S)</dt><dd>2.8 / 18 L</dd></div><div class="live-val"><dt>Live PaCO\u2082</dt><dd id="alPaco2">\u2013</dd></div><div class="live-val"><dt>Live BOLD</dt><dd id="alBold">\u2013</dd></div></dl>' +
            '<div class="arch-diag">' + SVG_GAS + '</div>' +
          '</div>' +
          '<div class="arch-stage"><canvas id="archC3"></canvas></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Lung volume V(t) &amp; intrathoracic effort modulate autonomic beat clock</span></div>' +
        '<section class="arch-layer tone-heart" aria-label="Layer 4: Cardiorespiratory coupling">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>4. Cardiorespiratory coupling</h2><div class="arch-tags"><code class="arch-mod">sensors.py</code><span class="arch-win tone-heart">60 s + 5 s</span></div></div>' +
            '<div class="arch-eq"><div>f<sub>HR</sub>(t) = f<sub>0</sub> + k<sub>RSA</sub>\u00b7V\u0303(t) + k<sub>M</sub>\u00b7m(0.1 Hz)</div><div>ECG: QRS tilt &nbsp;\u00b7&nbsp; PPG: pulsus paradoxus + PTT</div></div>' +
            '<dl class="arch-kv"><div><dt>Baseline f\u2080</dt><dd id="apHr0">\u2013</dd></div><div><dt>RSA swing</dt><dd id="apRsa">\u2013</dd></div><div><dt>Mayer wave</dt><dd id="apMayer">\u2013</dd></div><div><dt>QRS tilt</dt><dd id="apQrs">\u2013</dd></div><div class="live-val full"><dt>Live HR</dt><dd id="alHr">\u2013</dd></div></dl>' +
            '<div class="arch-diag">' + SVG_CARD + '</div>' +
          '</div>' +
          '<div class="arch-stage arch-grid-b4"><div class="arch-cell"><canvas id="archC4HR"></canvas></div><div class="arch-cell"><canvas id="archC4ECG"></canvas></div></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Shared physiological state x(t) \u2192 forward sensor operators H[x] &amp; inverse replay</span></div>' +
        '<section class="arch-layer tone-alt" aria-label="Layer 5: Forward sensors and inverse replay">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>5. Forward sensors &amp; replay</h2><div class="arch-tags"><code class="arch-mod">sensors.py / replay.py</code><span class="arch-win tone-alt">Native fs</span></div></div>' +
            '<div class="arch-eq"><div>y\u0302(t) = H[x(t)] + \u03b7(t) &nbsp;(forward hardware)</div><div>x\u0302(t), [p<sub>05</sub>, p<sub>95</sub>] &nbsp;(90% credible replay)</div></div>' +
            '<dl class="arch-kv"><div><dt>AC high-pass</dt><dd id="apHp">\u2013</dd></div><div><dt>Belt clip</dt><dd id="apClip">\u2013</dd></div><div><dt>MRI TR</dt><dd id="apTr">\u2013</dd></div><div><dt>Capno delay</dt><dd id="apCapD">\u2013</dd></div><div class="live-val full"><dt>Belt status</dt><dd id="alClipNow">\u2013</dd></div></dl>' +
            '<div class="arch-diag">' + OBS_MATRIX + '</div>' +
          '</div>' +
          '<div class="arch-stage arch-grid-b5"><div class="arch-cell"><canvas id="archC5a"></canvas></div><div class="arch-cell"><canvas id="archC5b"></canvas></div><div class="arch-cell"><canvas id="archC5c"></canvas></div><div class="arch-cell"><canvas id="archC5d"></canvas></div></div>' +
        '</section>' +
      '</div>';

    $("archPreset").addEventListener("change", function (e) {
      if (root.PhrenicLab && C.isPreset(e.target.value)) { root.PhrenicLab.choosePreset(e.target.value); syncFromLab(); App.updateHash(); }
    });
    $("archEditLab").addEventListener("click", function () { location.hash = "#mode=lab"; });
    $("archPause").addEventListener("click", function () { paused = !paused; lastTs = null; $("archPause").textContent = paused ? "Resume" : "Pause"; });
    $("archSpeed").addEventListener("change", function (e) { speed = Number(e.target.value) || 1; });
    host.querySelectorAll("[data-aev]").forEach(function (b) {
      b.addEventListener("click", function () {
        if (!stream) return;
        stream.trigger(b.dataset.aev);
        if (paused) { paused = false; lastTs = null; $("archPause").textContent = "Pause"; }
        dirty = true;
      });
    });
  }

  function drawAll() {
    if (!active || !stream || !gas) return;
    var dur = 90, win = stream.window(dur, 0.02), fs = win.fs, p = win.params;
    var iEnd = Math.max(0, Math.floor((stream.time() - 0.02) * fs)), iStart = Math.max(0, iEnd - win.n + 1);
    var gWin = gas.slice(iStart, iEnd), card = cardiacSeries(win), off = win.labelOffset || 0;
    var lastK = Math.max(0, win.n - 1);
    updateParamPanels(p, { pmus: win.pmus[lastK], flow: win.flow[lastK], vol: win.volume[lastK], paco2: gWin.paco2[lastK], bold: gWin.bold[lastK], hr: card.hr[lastK], clipped: win.clipped && win.clipped[lastK] });

    var envT = [], envV = [];
    (win.breaths || []).forEach(function (b) { envT.push(0.5 * (b.lo + b.hi) / fs); envV.push(b.pmus || 0); });
    var spans1 = [];
    (win.sighWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.alt[0], "Sigh"]); });
    (win.holdWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.ink, "Hold"]); });
    (win.obstructiveWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.alt[0], "OSA"]); });
    drawChart($("archC1"), {
      h: 260, t0: 0, t1: dur, labelOffset: off, includeZero: true, steadyKey: "b1",
      title: "Rhythm & slow-wave phrenic drive (90 s live)", xLabel: "Time (s)", yLabel: "P_mus (cmH\u2082O)", leftColor: T.drive[0],
      legend: [{ label: "P_mus(t)", color: T.drive[0] }, { label: "Breath peaks", color: T.alt[0], dash: [4, 3] }],
      spans: spans1, series: [{ y: win.pmus, fs: fs, color: T.drive[0], width: 1.3 }, { t: envT, y: envV, color: T.alt[0], width: 1.5, dash: [4, 3] }]
    }, ranges);

    drawChart($("archC2Wave"), {
      h: 170, t0: dur - 12, t1: dur, labelOffset: off, rightAxis: true, includeZero: true, steadyKey: "b2",
      title: "Airflow Q(t) & phrenic effort P_mus(t) (12 s live)", xLabel: "Time (s)", yLabel: "Q (L/s)", yLabelR: "P_mus",
      leftColor: T.air[0], rightColor: T.drive[0], legend: [{ label: "Airflow Q", color: T.air[0] }, { label: "P_mus", color: T.drive[0] }],
      series: [{ y: win.flow, fs: fs, color: T.air[0], width: 1.65 }, { y: win.pmus, fs: fs, color: T.drive[0], width: 1.35, right: true }]
    }, ranges);
    var done = win.breaths.slice(-4), curLo = done.length ? done[done.length - 1].hi : Math.max(0, win.n - 5 * fs);
    function makeLoopSegs(xs, ys, col) {
      var segs = done.map(function (b) { return { xs: xs, ys: ys, lo: b.lo, hi: b.hi, color: col, alpha: b.sigh ? 0.55 : 0.28, width: 1.1, dash: b.sigh ? [4, 3] : null }; });
      if (win.n - 1 > curLo) segs.push({ xs: xs, ys: ys, lo: curLo, hi: win.n - 1, color: col, alpha: 1, width: 1.85, dot: true });
      return segs;
    }
    var fvCv = $("archC2FV"), kmCv = $("archC2KM");
    if (fvCv) { PL.loop(fvCv, { height: 192, segments: makeLoopSegs(win.volume, win.flow, T.air[0]), xLabel: "Volume above rest (L)", yLabel: "Flow (L/s)", xFromZero: true, steady: [ranges, "fv"] }); var cFv = fvCv.getContext("2d"); cFv.save(); cFv.scale(root.devicePixelRatio || 1, root.devicePixelRatio || 1); cFv.font = "600 11.5px " + T.sans; cFv.fillStyle = T.ink; cFv.fillText("Flow\u2013Volume loop", 52, 15); cFv.restore(); }
    if (kmCv) { PL.loop(kmCv, { height: 192, segments: makeLoopSegs(win.ab, win.rc, T.belt[0]), xLabel: "Abdomen band (L)", yLabel: "Chest band (L)", steady: [ranges, "km"] }); var cKm = kmCv.getContext("2d"); cKm.save(); cKm.scale(root.devicePixelRatio || 1, root.devicePixelRatio || 1); cKm.font = "600 11.5px " + T.sans; cKm.fillStyle = T.ink; cKm.fillText("Konno\u2013Mead loop", 52, 15); cKm.restore(); }

    drawChart($("archC3"), {
      h: 260, t0: 0, t1: dur, labelOffset: off, rightAxis: true, steadyKey: "b3",
      title: "Arterial PaCO\u2082 & delayed cortical BOLD (90 s live)", xLabel: "Time (s)",
      yLabel: "PaCO\u2082 (mmHg)", yLabelR: "BOLD (\u0394%)", leftColor: T.co2[0], rightColor: "#8b6cc1",
      legend: [{ label: "PaCO\u2082 (arterial)", color: T.co2[0] }, { label: "Cortical BOLD", color: T.co2[0], dash: [5, 3] }],
      spans: spans1, series: [{ y: gWin.paco2, fs: fs, color: T.co2[0], width: 1.7 }, { y: gWin.bold, fs: fs, color: T.co2[0], width: 1.5, dash: [5, 3], right: true }]
    }, ranges);

    drawChart($("archC4HR"), {
      h: 215, t0: dur - 60, t1: dur, labelOffset: off, rightAxis: true, steadyKey: "b4hr",
      title: "Heart rate & PPG envelope (60 s live)", xLabel: "Time (s)",
      yLabel: "HR (bpm)", yLabelR: "PPG amp", leftColor: T.heart[0], rightColor: "#d96b66",
      legend: [{ label: "HR (bpm)", color: T.heart[0] }, { label: "PPG envelope", color: T.heart[0], dash: [4, 3] }],
      series: [{ y: card.hr, fs: fs, color: T.heart[0], width: 1.6 }, { y: card.pwa, fs: fs, color: T.heart[0], width: 1.35, dash: [4, 3], right: true }]
    }, ranges);
    drawChart($("archC4ECG"), {
      h: 215, t0: dur - 5, t1: dur, labelOffset: off, padL: 36, steadyKey: "b4ecg",
      title: "ECG QRS detail (5 s live)", xLabel: "Time (s)", yLabel: "ECG", leftColor: T.heart[0],
      series: [{ t: win.ecgTime, y: win.ecg, color: T.heart[0], width: 1.25, noDecimate: true }]
    }, ranges);

    var t5a0 = dur - 18, t5a1 = dur, i5a = Math.round(t5a0 * fs);
    var vNorm = new Float64Array(win.n), bNorm = new Float64Array(win.n), vHi = 0.01, bMid = 0, bHi = 0.01, cnt = Math.max(1, win.n - i5a), i;
    for (i = i5a; i < win.n; i++) { if (win.volume[i] > vHi) vHi = win.volume[i]; bMid += win.belt[i]; }
    bMid /= cnt;
    for (i = i5a; i < win.n; i++) { var d = Math.abs(win.belt[i] - bMid); if (d > bHi) bHi = d; }
    for (i = 0; i < win.n; i++) { vNorm[i] = win.volume[i] / vHi; bNorm[i] = 0.5 + 0.5 * (win.belt[i] - bMid) / bHi; }
    var clipSpans = [];
    if (win.clipped) {
      var inC = false, cs = 0;
      for (i = i5a; i < win.n; i++) { if (win.clipped[i] && !inC) { inC = true; cs = i / fs; } else if (!win.clipped[i] && inC) { inC = false; clipSpans.push([cs, i / fs, T.alt[0], "Clipped"]); } }
      if (inC) clipSpans.push([cs, (win.n - 1) / fs, T.alt[0], "Clipped"]);
    }
    (win.looseWindows || []).forEach(function (w) { clipSpans.push([w[0], w[1], T.alt[0], "Loose"]); });
    drawChart($("archC5a"), {
      h: 180, t0: t5a0, t1: t5a1, labelOffset: off, padL: 36, steadyKey: "b5a",
      title: "(a) AC scanner belt vs true volume", xLabel: "Time (s)", yLabel: "Norm.",
      legend: [{ label: "True V", color: T.ink }, { label: "AC belt", color: T.belt[0] }], spans: clipSpans,
      series: [{ y: vNorm, fs: fs, color: T.ink, width: 1.2 }, { y: bNorm, fs: fs, color: T.belt[0], width: 1.6 }]
    }, ranges);
    drawChart($("archC5b"), {
      h: 180, t0: t5a0, t1: t5a1, labelOffset: off, padL: 38, includeZero: true, steadyKey: "b5b",
      title: "(b) CO\u2082 capnogram (Phase III)", xLabel: "Time (s)", yLabel: "mmHg", leftColor: T.co2[0],
      series: [{ y: win.capno, fs: fs, color: T.co2[0], width: 1.6 }]
    }, ranges);
    drawChart($("archC5c"), {
      h: 180, t0: dur - 24, t1: dur, labelOffset: off, padL: 38, steadyKey: "b5c",
      title: "(c) MRI B\u2080 shift (TR = " + f1(p.mri_tr_s, 2) + " s)", xLabel: "Time (s)", yLabel: "PE (mm)", leftColor: T.air[0],
      legend: [{ label: "Sub-TR", color: T.air[0] }, { label: "Volume TR", color: T.alt[0], dots: true }],
      series: [{ t: win.mriSubTime, y: win.mriSub, color: T.air[0], width: 1.4 }, { t: win.mriVolTime, y: win.mriVol, color: T.alt[0], dots: true }]
    }, ranges);
    var rep = liveReplayBand(win, dur - 20, dur);
    drawChart($("archC5d"), {
      h: 180, t0: dur - 20, t1: dur, labelOffset: off, padL: 38, includeZero: true, steadyKey: "b5d",
      title: "(d) Inverse replay (90% credible band)", xLabel: "Time (s)", yLabel: "V (L)",
      legend: [{ label: "True V", color: T.ink }, { label: "90% band", color: T.alt[0], band: true }],
      band: { t: rep.t, lo: rep.p05, hi: rep.p95, color: T.alt[0] },
      series: [{ t: rep.t, y: rep.med, color: T.alt[0], width: 1.4 }, { t: rep.t, y: rep.truth, color: T.ink, width: 1.2 }]
    }, ranges);
  }

  function frame(ts) {
    if (!active || !stream || !gas) return;
    var dt = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    if (!paused) { liveClock += dt * speed; stream.advanceTo(liveClock); gas.catchUp(stream); dirty = true; }
    if (dirty && (ts - lastDraw >= 55 || lastDraw === 0)) { dirty = false; lastDraw = ts; drawAll(); }
  }

  App.register("architecture", {
    title: "Architecture",
    activate: function (params) {
      buildMarkup(); active = true;
      if (params.preset && C.isPreset(params.preset) && root.PhrenicLab) root.PhrenicLab.choosePreset(params.preset);
      syncFromLab(); drawAll();
    },
    deactivate: function () { active = false; lastTs = null; },
    frame: frame,
    resize: function () { ranges = {}; dirty = true; drawAll(); },
    hash: function () {
      var m = root.PhrenicLab ? root.PhrenicLab.meta() : null;
      return m && m.activePreset && m.activePreset !== "quiet_rest" && m.activePreset !== "custom" ? { preset: m.activePreset } : {};
    }
  });
})(window);
