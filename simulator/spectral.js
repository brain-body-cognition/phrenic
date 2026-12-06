/* Lab "Phase & Spectrum" views: a sliding-window respiratory spectrogram and a polar plot of
   heart rate against breath phase. Exposes window.PhrenicSpectral = { drawSpectrogram, drawPolarPhase }.
   Works on a stream.js window or a sim.js snapshot. */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme, PL = root.PhrenicPlot;
  var F_LO = 0.04, F_HI = 0.65;

  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }

  // Navy -> teal -> gold, interpolated in RGB through roughly even steps of lightness.
  var STOPS = [[0, [11, 30, 51]], [0.28, [16, 76, 102]], [0.52, [1, 150, 140]], [0.74, [1, 207, 186]], [0.88, [190, 214, 120]], [1, [245, 197, 66]]];
  function cmap(v) {
    v = clamp(v, 0, 1);
    for (var i = 1; i < STOPS.length; i++) {
      if (v <= STOPS[i][0]) {
        var a = STOPS[i - 1], b = STOPS[i], f = (v - a[0]) / (b[0] - a[0]);
        return [0, 1, 2].map(function (k) { return Math.round(a[1][k] + (b[1][k] - a[1][k]) * f); });
      }
    }
    return STOPS[STOPS.length - 1][1];
  }

  // Power at frequencies freqs (Hz) of a Hann-windowed, mean-removed segment, by direct DFT.
  function segmentPower(x, i0, n, fs, freqs) {
    var seg = new Float64Array(n), m = 0, i, out = new Float64Array(freqs.length);
    for (i = 0; i < n; i++) m += x[i0 + i];
    m /= n;
    for (i = 0; i < n; i++) seg[i] = (x[i0 + i] - m) * (0.5 - 0.5 * Math.cos(2 * Math.PI * i / (n - 1)));
    for (var k = 0; k < freqs.length; k++) {
      var w = 2 * Math.PI * freqs[k] / fs, c = Math.cos(w), s = Math.sin(w), re = 0, im = 0, cr = 1, ci = 0;
      for (i = 0; i < n; i++) { re += seg[i] * cr; im -= seg[i] * ci; var t = cr * c - ci * s; ci = cr * s + ci * c; cr = t; }
      out[k] = re * re + im * im;
    }
    return out;
  }

  // Columns every hop seconds over the last span seconds; frequency bins 0.005 Hz apart
  // (finer than the 1/16 Hz resolution of the window, as zero-padding would give).
  function spectrogram(x, time, fs, span, winS, hopS) {
    var n = x.length, wn = Math.min(n, Math.round(winS * fs)), freqs = [], cols = [];
    for (var f = F_LO; f <= F_HI + 1e-9; f += 0.005) freqs.push(f);
    if (wn < 4 * fs) return { freqs: freqs, cols: cols };
    var tEnd = time[n - 1], tStart = Math.max(time[0] + winS / 2, tEnd - span), step = Math.max(1, Math.round(hopS * fs));
    for (var c = Math.round((tStart - time[0]) * fs); c + wn / 2 <= n; c += step) {
      var i0 = Math.round(c - wn / 2);
      if (i0 < 0) continue;
      cols.push({ t: time[Math.min(n - 1, c)], p: segmentPower(x, i0, wn, fs, freqs) });
    }
    return { freqs: freqs, cols: cols };
  }

  function drawSpectrogram(cv, sim, span, opts) {
    opts = opts || {};
    var W = cv.parentElement.clientWidth, H = opts.height || 196, ctx = PL.setup(cv, W, H);
    var box = { l: 44, r: W - 30, t: 18, b: H - 34 }, x = opts.signal === "belt" ? sim.belt : sim.flow;
    span = Math.min(span || 60, 90);
    var sg = spectrogram(x, sim.time, sim.fs, span, opts.windowS || 16, opts.hopS || 1);
    ctx.font = "11px " + T.sans;
    if (!sg.cols.length) { ctx.fillStyle = T.muted; ctx.fillText("Needs at least 16 s of recording\u2026", box.l, 30); return null; }
    var dt = sg.cols.length > 1 ? sg.cols[1].t - sg.cols[0].t : 1, bpmLo = F_LO * 60, bpmHi = F_HI * 60;
    // The axis spans the analysed columns, so a short recording leaves no empty strip.
    var t1 = sg.cols[sg.cols.length - 1].t + dt / 2, t0 = Math.max(t1 - span, sg.cols[0].t - dt / 2);
    span = t1 - t0;
    function X(t) { return box.l + (t - t0) / span * (box.r - box.l); }
    function Y(bpm) { return box.b - (bpm - bpmLo) / (bpmHi - bpmLo) * (box.b - box.t); }
    // Log power, normalised to the loudest bin in view with a 30 dB floor.
    var mx = 1e-30;
    sg.cols.forEach(function (c) { for (var k = 0; k < c.p.length; k++) if (c.p[k] > mx) mx = c.p[k]; });
    var bh = (box.b - box.t) / sg.freqs.length;
    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    sg.cols.forEach(function (c) {
      var xa = Math.max(box.l, X(c.t - dt / 2)), xb = Math.min(box.r, X(c.t + dt / 2));
      if (xb <= xa) return;
      for (var k = 0; k < sg.freqs.length; k++) {
        var rgb = cmap(1 + 10 * Math.log10(c.p[k] / mx + 1e-12) / 30);
        ctx.fillStyle = "rgb(" + rgb.join(",") + ")";
        ctx.fillRect(xa, Y(sg.freqs[k] * 60) - bh, xb - xa + 0.6, bh + 0.6);
      }
    });
    ctx.restore();
    ctx.strokeStyle = T.line; ctx.lineWidth = 1; ctx.strokeRect(box.l + 0.5, box.t + 0.5, box.r - box.l, box.b - box.t);
    ctx.fillStyle = T.muted; ctx.textAlign = "right";
    [5, 10, 15, 20, 25, 30, 35].forEach(function (b) {
      var y = Y(b);
      ctx.fillText(String(b), box.l - 6, y + 4);
      ctx.strokeStyle = "rgba(255,255,255,0.12)"; ctx.beginPath(); ctx.moveTo(box.l, Math.round(y) + 0.5); ctx.lineTo(box.r, Math.round(y) + 0.5); ctx.stroke();
    });
    ctx.textAlign = "left";
    [0.1, 0.2, 0.3, 0.4, 0.5, 0.6].forEach(function (hz) { ctx.fillText(hz.toFixed(1), box.r + 5, Y(hz * 60) + 4); });
    ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = "center"; ctx.fillText("Breaths/min", 0, 0); ctx.restore();
    ctx.fillText("Hz", box.r + 5, box.t - 6);
    var step = PL.timeStep(span), off = sim.labelOffset || 0;
    ctx.textAlign = "center";
    for (var s = Math.ceil((t0 + off) / step) * step; s <= t1 + off + 1e-9; s += step) {
      var gx = X(s - off);
      if (gx > box.l + 8 && gx < box.r - 8) ctx.fillText(String(+s.toFixed(1)), gx, box.b + 14);
    }
    ctx.fillText("Time (s)", (box.l + box.r) / 2, H - 4);
    // fMRI Nyquist: breathing faster than this aliases when sampled once per volume.
    var tr = sim.params && sim.params.mri_tr_s, nyq = tr ? 30 / tr : NaN;
    if (isFinite(nyq) && nyq > bpmLo && nyq < bpmHi) {
      var ny = Math.round(Y(nyq)) + 0.5, amber = T.drive[1];
      ctx.strokeStyle = amber; ctx.lineWidth = 1.4; ctx.setLineDash([6, 4]);
      ctx.beginPath(); ctx.moveTo(box.l, ny); ctx.lineTo(box.r, ny); ctx.stroke(); ctx.setLineDash([]);
      var lbl = "MRI Nyquist " + nyq.toFixed(1) + "/min";
      ctx.font = "600 11px " + T.sans;
      var lw = ctx.measureText(lbl).width, ly = ny - 18 < box.t ? ny + 4 : ny - 18;
      ctx.fillStyle = T.rgba(T.navy, 0.82); ctx.fillRect(box.r - lw - 12, ly, lw + 8, 15);
      ctx.fillStyle = amber; ctx.textAlign = "right"; ctx.fillText(lbl, box.r - 8, ly + 11);
    }
    ctx.textAlign = "left";
    return { cols: sg.cols.length, nyquist: nyq };
  }

  // ------------------------------------------------------------------
  // Polar phase: heart rate against breath phase.
  // ------------------------------------------------------------------
  // Breaths as sample ranges, from a live window (lo/hi) or a snapshot (truth table).
  function breathRanges(sim) {
    if (sim.breaths && sim.breaths.length) return sim.breaths.filter(function (b) { return !b.sigh; }).map(function (b) { return [b.lo, b.hi]; });
    return (sim.truth || []).filter(function (b) { return !b.is_sigh; }).map(function (b) {
      return [Math.round(b.start_s * sim.fs), Math.min(sim.n - 1, Math.round(b.end_s * sim.fs))];
    });
  }
  function rPeakTimes(sim) {
    var e = sim.ecg, t = sim.ecgTime, out = [], mx = 0, last = -Infinity, i;
    if (!e) return out;
    for (i = 0; i < e.length; i++) if (e[i] > mx) mx = e[i];
    for (i = 1; i < e.length - 1; i++) {
      if (e[i] < 0.55 * mx || e[i] < e[i - 1] || e[i] < e[i + 1] || t[i] - last < 0.3) continue;
      out.push(t[i]); last = t[i];
    }
    return out;
  }
  // Phase in degrees: 0-180 from breath onset to peak volume, 180-360 from peak volume to the next onset.
  function phaseAt(t, ranges, sim) {
    var k = (t - sim.time[0]) * sim.fs;
    for (var j = 0; j < ranges.length; j++) {
      var lo = ranges[j][0], hi = ranges[j][1];
      if (k < lo || k >= hi) continue;
      var pk = lo, pv = -Infinity;
      for (var i = lo; i <= hi; i++) if (sim.volume[i] > pv) { pv = sim.volume[i]; pk = i; }
      if (pk <= lo || pk >= hi) return NaN;
      return k < pk ? 180 * (k - lo) / (pk - lo) : 180 + 180 * (k - pk) / (hi - pk);
    }
    return NaN;
  }

  function drawPolarPhase(cv, sim, opts) {
    opts = opts || {};
    var W = cv.parentElement.clientWidth, H = opts.height || 206, ctx = PL.setup(cv, W, H), nb = clamp(opts.bins || 16, 12, 18);
    var beats = sim.beats && sim.beats.length ? Array.from(sim.beats) : rPeakTimes(sim), ranges = breathRanges(sim);
    var amp = sim.pulseAmp && sim.pulseAmp.length === beats.length ? sim.pulseAmp : null;
    var hr = new Float64Array(nb), cnt = new Float64Array(nb), pa = new Float64Array(nb), sx = 0, sy = 0, sw = 0, all = [];
    for (var i = 1; i < beats.length; i++) {
      var tm = 0.5 * (beats[i] + beats[i - 1]), rate = 60 / (beats[i] - beats[i - 1]), ph = phaseAt(tm, ranges, sim);
      if (!isFinite(ph) || rate < 25 || rate > 220) continue;
      var b = Math.min(nb - 1, Math.floor(ph / 360 * nb));
      hr[b] += rate; cnt[b]++; if (amp) pa[b] += amp[i];
      all.push([ph, rate]);
    }
    ctx.font = "11px " + T.sans;
    if (all.length < nb) { ctx.fillStyle = T.muted; ctx.fillText("Waiting for more heartbeats\u2026", 10, 24); return null; }
    var meanHr = all.reduce(function (s, a) { return s + a[1]; }, 0) / all.length;
    // Resultant vector of phase weighted by heart rate above its mean: points to the RSA peak.
    all.forEach(function (a) { var w = a[1] - meanHr, r = a[0] * Math.PI / 180; sx += w * Math.sin(r); sy += w * Math.cos(r); sw += Math.abs(w); });
    var peakDeg = ((Math.atan2(sx, sy) * 180 / Math.PI) + 360) % 360, rlen = sw > 0 ? Math.hypot(sx, sy) / sw : 0;
    var prof = [], ampProf = [], lo = Infinity, hi = -Infinity, alo = Infinity, ahi = -Infinity, k;
    for (k = 0; k < nb; k++) {
      prof.push(cnt[k] ? hr[k] / cnt[k] : NaN);
      ampProf.push(cnt[k] && amp ? pa[k] / cnt[k] : NaN);
    }
    // Fill empty bins from neighbours, then smooth circularly with a 1-2-1 kernel.
    function fillSmooth(a) {
      var f = a.map(function (v, j) { if (isFinite(v)) return v; for (var d = 1; d < nb; d++) { var u = a[(j + d) % nb]; if (isFinite(u)) return u; } return 0; });
      return f.map(function (v, j) { return 0.25 * f[(j + nb - 1) % nb] + 0.5 * v + 0.25 * f[(j + 1) % nb]; });
    }
    prof = fillSmooth(prof);
    prof.forEach(function (v) { lo = Math.min(lo, v); hi = Math.max(hi, v); });
    if (amp) { ampProf = fillSmooth(ampProf); ampProf.forEach(function (v) { alo = Math.min(alo, v); ahi = Math.max(ahi, v); }); }
    var top = 20, cx = W / 2, cy = top + (H - top) / 2, R = Math.max(30, Math.min(W / 2 - 70, (H - top) / 2 - 22)), r0 = R * 0.28;
    function pt(deg, rad) { var a = deg * Math.PI / 180; return [cx + rad * Math.sin(a), cy - rad * Math.cos(a)]; }
    function radial(v, a, b) { return r0 + (R - r0) * (b - a > 1e-9 ? (v - a) / (b - a) : 0.5); }
    ctx.strokeStyle = T.grid; ctx.lineWidth = 1;
    [r0, (r0 + R) / 2, R].forEach(function (rr) { ctx.beginPath(); ctx.arc(cx, cy, rr, 0, 2 * Math.PI); ctx.stroke(); });
    ctx.fillStyle = T.rgba(T.drive[0], 0.06); ctx.beginPath(); ctx.moveTo(cx, cy); ctx.arc(cx, cy, R, -Math.PI / 2, Math.PI / 2); ctx.closePath(); ctx.fill();
    [[0, "Insp onset", "center", -8], [90, "Peak insp", "left", 4], [180, "Exp onset", "center", 15], [270, "Late exp", "right", 4]].forEach(function (l) {
      var p = pt(l[0], R + 6), q = pt(l[0], r0);
      ctx.strokeStyle = T.line; ctx.beginPath(); ctx.moveTo(q[0], q[1]); ctx.lineTo(pt(l[0], R)[0], pt(l[0], R)[1]); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.textAlign = l[2];
      ctx.fillText(l[1], p[0] + (l[2] === "left" ? 2 : l[2] === "right" ? -2 : 0), p[1] + l[3]);
    });
    function closed(values, a, b, colour, width, dash) {
      ctx.beginPath();
      for (var j = 0; j <= nb; j++) {
        var q = pt((j % nb + 0.5) * 360 / nb, radial(values[j % nb], a, b));
        if (j) ctx.lineTo(q[0], q[1]); else ctx.moveTo(q[0], q[1]);
      }
      ctx.strokeStyle = colour; ctx.lineWidth = width; ctx.setLineDash(dash || []); ctx.stroke(); ctx.setLineDash([]);
    }
    if (amp && opts.overlay !== false) closed(ampProf, alo, ahi, T.air[0], 1.4, [4, 3]);
    closed(prof, lo, hi, T.heart[0], 2.2);
    var tip = pt(peakDeg, r0 + (R - r0) * clamp(rlen * 2.2, 0.25, 1)), hc = T.heart[0];
    ctx.strokeStyle = hc; ctx.fillStyle = hc; ctx.lineWidth = 1.8;
    ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(tip[0], tip[1]); ctx.stroke();
    var ang = Math.atan2(tip[1] - cy, tip[0] - cx);
    ctx.beginPath(); ctx.moveTo(tip[0], tip[1]);
    ctx.lineTo(tip[0] - 8 * Math.cos(ang - 0.4), tip[1] - 8 * Math.sin(ang - 0.4));
    ctx.lineTo(tip[0] - 8 * Math.cos(ang + 0.4), tip[1] - 8 * Math.sin(ang + 0.4)); ctx.closePath(); ctx.fill();
    ctx.textAlign = "left"; ctx.font = "600 12px " + T.sans; ctx.fillStyle = hc;
    var head = "RSA peak at " + Math.round(peakDeg) + "\u00b0";
    ctx.fillText(head, 6, 13);
    ctx.font = "11px " + T.sans; ctx.fillStyle = T.muted;
    ctx.fillText("HR " + lo.toFixed(1) + "\u2013" + hi.toFixed(1) + " bpm, inner to outer ring", 14 + ctx.measureText(head).width * 1.1, 13);
    if (amp && opts.overlay !== false) { ctx.fillStyle = T.air[0]; ctx.fillText("dashed: pulse amplitude", 6, H - 6); }
    return { peakDeg: peakDeg, resultant: rlen, hrRange: [lo, hi], beats: all.length };
  }

  root.PhrenicSpectral = { drawSpectrogram: drawSpectrogram, drawPolarPhase: drawPolarPhase };
})(window);
