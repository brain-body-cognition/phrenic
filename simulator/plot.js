/* Small canvas plotting helpers shared by Explore, Compare and Lab. */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme;

  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }

  function setup(cv, w, h) {
    var dpr = root.devicePixelRatio || 1, wp = Math.round(w * dpr), hp = Math.round(h * dpr);
    if (cv.width !== wp || cv.height !== hp) {
      cv.style.width = w + "px"; cv.style.height = h + "px";
      cv.width = wp; cv.height = hp;
    }
    var ctx = cv.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return ctx;
  }

  function niceTicks(lo, hi, n) {
    var span = hi - lo, raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw))), steps = [1, 2, 2.5, 5, 10], st = mag;
    for (var i = 0; i < steps.length; i++) if (raw <= steps[i] * mag) { st = steps[i] * mag; break; }
    var out = [];
    for (var v = Math.ceil(lo / st) * st; v <= hi + 1e-9; v += st) out.push(+v.toFixed(6));
    return out;
  }
  function tickText(v, step) {
    var d = step >= 1 ? 0 : step >= 0.1 ? 1 : step >= 0.01 ? 2 : 3;
    return Number(v).toFixed(d).replace("-", "\u2212");
  }
  function timeStep(span) { return span <= 6 ? 1 : span <= 14 ? 2 : span <= 40 ? 5 : 10; }

  // Index of the first sample at or after time v.
  function firstAt(t, v) { var lo = 0, hi = t.length; while (lo < hi) { var m = (lo + hi) >> 1; if (t[m] < v) lo = m + 1; else hi = m; } return lo; }

  // Value range of the series within the visible time window.
  function rangeVis(list, a, b) {
    var lo = Infinity, hi = -Infinity;
    list.forEach(function (sr) {
      var i0 = Math.max(0, firstAt(sr.t, a) - 1), i1 = Math.min(sr.y.length, firstAt(sr.t, b) + 1);
      for (var i = i0; i < i1; i++) { var v = sr.y[i]; if (v < lo) lo = v; if (v > hi) hi = v; }
    });
    if (!isFinite(lo)) { lo = -1; hi = 1; }
    if (hi - lo < 1e-9) { lo -= 0.5; hi += 0.5; }
    return [lo, hi];
  }

  // Live scales widen at once and narrow slowly, so scrolling traces don't jump.
  function steady(store, key, r) {
    var old = store[key];
    if (!old) { store[key] = r.slice(); return r; }
    var lo = r[0] < old[0] ? r[0] : old[0] + (r[0] - old[0]) * 0.04;
    var hi = r[1] > old[1] ? r[1] : old[1] + (r[1] - old[1]) * 0.04;
    store[key] = [lo, hi];
    return [lo, hi];
  }

  // One line, with min/max decimation when there are more samples than pixels.
  function drawSeries(ctx, s, X, Y) {
    var t = s.t, y = s.y, n = t.length;
    if (!n) return;
    ctx.save();
    ctx.globalAlpha = s.alpha || 1;
    ctx.strokeStyle = ctx.fillStyle = s.color;
    ctx.lineWidth = s.width || 1.4;
    ctx.lineJoin = "round";
    ctx.setLineDash(s.dash || []);
    if (s.dots) {
      for (var d = 0; d < n; d++) { ctx.beginPath(); ctx.arc(X(t[d]), Y(y[d]), 2.6, 0, 2 * Math.PI); ctx.fill(); }
      ctx.restore();
      return;
    }
    if (s.fillBelow !== undefined) {
      // Shade between the line and a baseline wherever the line dips below it.
      var base = Y(s.fillBelow);
      ctx.save();
      ctx.fillStyle = s.fillColor;
      ctx.beginPath(); ctx.moveTo(X(t[0]), base);
      for (var f = 0; f < n; f++) ctx.lineTo(X(t[f]), Math.max(base, Y(y[f])));
      ctx.lineTo(X(t[n - 1]), base); ctx.closePath(); ctx.fill();
      ctx.restore();
    }
    ctx.beginPath();
    var spanPx = Math.abs(X(t[n - 1]) - X(t[0])) || 1;
    if (n <= spanPx * 2) {
      for (var i = 0; i < n; i++) { if (i) ctx.lineTo(X(t[i]), Y(y[i])); else ctx.moveTo(X(t[i]), Y(y[i])); }
    } else {
      var col = null, mn = 0, mx = 0, started = false;
      for (var j = 0; j <= n; j++) {
        var px = j < n ? Math.floor(X(t[j])) : null;
        if (px !== col) {
          if (col !== null) {
            if (!started) { ctx.moveTo(col + 0.5, Y(mn)); started = true; } else ctx.lineTo(col + 0.5, Y(mn));
            ctx.lineTo(col + 0.5, Y(mx));
          }
          if (j < n) { col = px; mn = mx = y[j]; }
        } else { if (y[j] < mn) mn = y[j]; if (y[j] > mx) mx = y[j]; }
      }
    }
    ctx.stroke();
    ctx.restore();
  }

  // A time-series panel: { height, t0, span, series, yRange, steady: [store, key], zero, xAxis, xLabel, bands, labelOffset }.
  function chart(cv, o) {
    var W = cv.parentElement.clientWidth, H = o.height || 150, ctx = setup(cv, W, H);
    var showX = o.xAxis !== false, box = { l: o.left || 40, r: W - 6, t: 6, b: H - (showX ? (o.xLabel ? 34 : 20) : 6) };
    var t0 = o.t0 || 0, span = o.span, rangeList = o.series.slice();
    if (!o.yRange && o.ribbons) {
      o.ribbons.forEach(function (rb) {
        if (rb && rb.band) { rangeList.push({ t: rb.band.t, y: rb.band.lo90 }, { t: rb.band.t, y: rb.band.hi90 }); }
      });
    }
    var r = o.yRange || rangeVis(rangeList, t0, t0 + span);
    if (o.steady) r = steady(o.steady[0], o.steady[1], r);
    var pad = (r[1] - r[0]) * 0.08, lo = r[0] - pad, hi = r[1] + pad;
    function X(t) { return box.l + (t - t0) / span * (box.r - box.l); }
    function Y(v) { return box.b - (v - lo) / (hi - lo) * (box.b - box.t); }
    ctx.font = "11px " + T.sans; ctx.lineWidth = 1;
    var ticks = niceTicks(r[0], r[1], clamp(Math.floor((box.b - box.t) / 26), 3, 6)), ts = ticks.length > 1 ? ticks[1] - ticks[0] : 1;
    ctx.textAlign = "right";
    ticks.forEach(function (v) {
      var y = Math.round(Y(v)) + 0.5;
      ctx.strokeStyle = T.grid; ctx.beginPath(); ctx.moveTo(box.l, y); ctx.lineTo(box.r, y); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.fillText(tickText(v, ts), box.l - 6, y + 4);
    });
    var step = timeStep(span), off = o.labelOffset || 0;
    ctx.textAlign = "center";
    for (var s = Math.ceil((t0 + off) / step - 1e-9) * step; s <= t0 + off + span + 1e-9; s += step) {
      var x = Math.round(X(s - off)) + 0.5;
      ctx.strokeStyle = T.grid; ctx.beginPath(); ctx.moveTo(x, box.t); ctx.lineTo(x, box.b); ctx.stroke();
      if (showX && x > box.l + 8 && x < box.r - 8) { ctx.fillStyle = T.muted; ctx.fillText(String(+s.toFixed(2)), x, box.b + 14); }
    }
    if (showX && o.xLabel) { ctx.fillStyle = T.muted; ctx.fillText(o.xLabel, (box.l + box.r) / 2, H - 4); }
    ctx.textAlign = "left";
    ctx.strokeStyle = T.line; ctx.beginPath(); ctx.moveTo(box.l + 0.5, box.t); ctx.lineTo(box.l + 0.5, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    ctx.save();
    ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    (o.bands || []).forEach(function (b) { ctx.fillStyle = b.fill; ctx.fillRect(X(b.a), box.t, Math.max(1.5, X(b.b) - X(b.a)), box.b - box.t); });
    if (o.zero && lo < 0 && hi > 0) {
      ctx.strokeStyle = "#b4bcc7"; ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(box.l, Math.round(Y(0)) + 0.5); ctx.lineTo(box.r, Math.round(Y(0)) + 0.5); ctx.stroke(); ctx.setLineDash([]);
    }
    if (o.ribbons && root.PhrenicCI) {
      o.ribbons.forEach(function (rb) { if (rb && rb.band) root.PhrenicCI.drawRibbon(ctx, rb.band, rb.color, X, Y); });
    }
    o.series.forEach(function (sr) { drawSeries(ctx, sr, X, Y); });
    ctx.restore();
    return { X: X, Y: Y, box: box, ctx: ctx };
  }

  // Phase-plane loops: { height, segments: [{xs, ys, lo, hi, color, alpha, width, dash, dot}], xLabel, yLabel, xFromZero, steady, xRange, yRange }.
  function loop(cv, o) {
    var W = cv.parentElement.clientWidth, H = o.height || clamp(Math.round(W * 0.78), 180, 300), ctx = setup(cv, W, H);
    var box = { l: 48, r: W - 8, t: 8, b: H - 36 }, segs = o.segments.filter(function (s) { return s.hi > s.lo; });
    if (!segs.length) { ctx.fillStyle = T.muted; ctx.font = "13px " + T.sans; ctx.fillText("Waiting for a complete breath\u2026", box.l, 30); return; }
    var xr = [Infinity, -Infinity], yr = [Infinity, -Infinity];
    segs.forEach(function (sg) {
      for (var i = sg.lo; i <= sg.hi; i++) {
        var xv = sg.xs[i], yv = sg.ys[i];
        if (xv < xr[0]) xr[0] = xv;
        if (xv > xr[1]) xr[1] = xv;
        if (yv < yr[0]) yr[0] = yv;
        if (yv > yr[1]) yr[1] = yv;
      }
    });
    if (o.xRange) xr = o.xRange.slice();
    if (o.yRange) yr = o.yRange.slice();
    if (o.xFromZero) xr[0] = Math.min(0, xr[0]);
    if (o.steady) { xr = steady(o.steady[0], o.steady[1] + "x", xr); yr = steady(o.steady[0], o.steady[1] + "y", yr); }
    var xp = (xr[1] - xr[0]) * 0.06 || 0.1, yp = (yr[1] - yr[0]) * 0.08 || 0.1;
    var x0 = o.xFromZero ? xr[0] : xr[0] - xp, x1 = xr[1] + xp, y0 = yr[0] - yp, y1 = yr[1] + yp;
    function X(v) { return box.l + (v - x0) / (x1 - x0) * (box.r - box.l); }
    function Y(v) { return box.b - (v - y0) / (y1 - y0) * (box.b - box.t); }
    ctx.font = "11px " + T.sans; ctx.lineWidth = 1;
    var xt = niceTicks(x0, x1, 4), yt = niceTicks(y0, y1, 4), xs = xt.length > 1 ? xt[1] - xt[0] : 1, ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    xt.forEach(function (v) {
      ctx.strokeStyle = T.grid; ctx.beginPath(); ctx.moveTo(Math.round(X(v)) + 0.5, box.t); ctx.lineTo(Math.round(X(v)) + 0.5, box.b); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(tickText(v, xs), X(v), box.b + 14);
    });
    yt.forEach(function (v) {
      ctx.strokeStyle = T.grid; ctx.beginPath(); ctx.moveTo(box.l, Math.round(Y(v)) + 0.5); ctx.lineTo(box.r, Math.round(Y(v)) + 0.5); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.textAlign = "right"; ctx.fillText(tickText(v, ys), box.l - 5, Y(v) + 4);
    });
    ctx.strokeStyle = T.line; ctx.beginPath(); ctx.moveTo(box.l + 0.5, box.t); ctx.lineTo(box.l + 0.5, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    if (y0 < 0 && y1 > 0) {
      ctx.strokeStyle = "#b4bcc7"; ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(box.l, Y(0)); ctx.lineTo(box.r, Y(0)); ctx.stroke(); ctx.setLineDash([]);
    }
    ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(o.xLabel, (box.l + box.r) / 2, H - 6);
    ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(o.yLabel, 0, 0); ctx.restore();
    ctx.textAlign = "left";
    ctx.save();
    ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    segs.forEach(function (sg) {
      ctx.beginPath();
      for (var j = sg.lo; j <= sg.hi; j++) { if (j === sg.lo) ctx.moveTo(X(sg.xs[j]), Y(sg.ys[j])); else ctx.lineTo(X(sg.xs[j]), Y(sg.ys[j])); }
      ctx.strokeStyle = sg.color; ctx.globalAlpha = sg.alpha === undefined ? 1 : sg.alpha; ctx.lineWidth = sg.width || 1.6;
      ctx.setLineDash(sg.dash || []);
      ctx.stroke();
      if (sg.dot) { ctx.fillStyle = sg.color; ctx.beginPath(); ctx.arc(X(sg.xs[sg.hi]), Y(sg.ys[sg.hi]), 3.5, 0, 2 * Math.PI); ctx.fill(); }
    });
    ctx.restore();
  }

  root.PhrenicPlot = { clamp: clamp, setup: setup, niceTicks: niceTicks, tickText: tickText, timeStep: timeStep, firstAt: firstAt,
    rangeVis: rangeVis, steady: steady, drawSeries: drawSeries, chart: chart, loop: loop };
})(window);
