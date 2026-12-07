/*
 * Architecture workspace: interactive mechanistic explainer of phrenic 0.6.0.
 * Drives BreathLive (synced two-way with Lab) across all five layers, highlighting
 * closed-loop CO2 chemoreflex, arterial baroreflex, sympathetic vasoconstriction,
 * alveolar O2/SpO2 kinetics, and Tier 2 AC-belt hypothesis scoring.
 */
(function (root) {
  "use strict";
  var App = root.Phrenic, S = root.BreathSim, Live = root.BreathLive, C = root.PhrenicCatalog;
  var T = root.PhrenicTheme, PL = root.PhrenicPlot, I = S._internal;
  function $(id) { return document.getElementById(id); }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function f1(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  function cardiacSeries(win) {
    var beats = win.beats || [], n = win.n, fs = win.fs;
    var hr = new Float64Array(n), tMid = [], hrPts = [], i;
    for (i = 1; i < beats.length; i++) {
      var rr = beats[i] - beats[i - 1];
      if (rr > 0.3 && rr < 2.2) { tMid.push(0.5 * (beats[i] + beats[i - 1])); hrPts.push(60 / rr); }
    }
    if (!tMid.length) { hr.fill(win.params.heart_rate_bpm || 68); return hr; }
    var j = 0;
    for (var m = 0; m < n; m++) {
      var t = m / fs;
      while (j + 1 < tMid.length && tMid[j + 1] < t) j++;
      if (t <= tMid[0]) hr[m] = hrPts[0];
      else if (j + 1 >= tMid.length) hr[m] = hrPts[hrPts.length - 1];
      else { var u = (t - tMid[j]) / Math.max(1e-6, tMid[j + 1] - tMid[j]); hr[m] = hrPts[j] + u * (hrPts[j + 1] - hrPts[j]); }
    }
    return hr;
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
          if (lgf.dots) { ctx.fillStyle = lgf.color; ctx.beginPath(); ctx.arc(rx + 6, ly - 4, 2.6, 0, 6.283); ctx.fill(); }
          else { ctx.strokeStyle = lgf.color; ctx.lineWidth = 1.6; ctx.setLineDash(lgf.dash || []); ctx.beginPath(); ctx.moveTo(rx, ly - 4); ctx.lineTo(rx + 12, ly - 4); ctx.stroke(); ctx.setLineDash([]); }
          rx += 16; ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lgf.label, rx, ly);
          rx += ctx.measureText(lgf.label).width + 10;
        }
      } else {
        for (var li = o.legend.length - 1; li >= 0; li--) {
          var lg = o.legend[li], tw = ctx.measureText(lg.label).width;
          rx -= tw; ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lg.label, rx, 13); rx -= 18;
          if (lg.dots) { ctx.fillStyle = lg.color; ctx.beginPath(); ctx.arc(rx + 7, 9, 2.8, 0, 6.283); ctx.fill(); }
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
      var lastLblX = -Infinity;
      o.spans.forEach(function (sp) {
        if (sp[1] < t0 || sp[0] > t1) return;
        var sx0 = X(Math.max(t0, sp[0])), sx1 = X(Math.min(t1, sp[1]));
        ctx.fillStyle = sp[2] || T.alt[0]; ctx.globalAlpha = 0.13;
        ctx.fillRect(sx0, box.t, Math.max(2, sx1 - sx0), box.b - box.t); ctx.globalAlpha = 1;
        if (sp[3] && sx1 - sx0 > 18 && sx0 + 3 >= lastLblX + 34) {
          ctx.font = "600 10px " + T.sans; ctx.fillStyle = sp[2] || T.muted; ctx.textAlign = "left";
          ctx.fillText(sp[3], sx0 + 3, box.t + 11);
          lastLblX = sx0 + 3 + ctx.measureText(sp[3]).width;
        }
      });
    }
    o.series.forEach(function (s) {
      var Yf = s.right ? YR : YL;
      if (s.dots) {
        ctx.fillStyle = s.color;
        for (var i = 0; i < s.y.length; i++) {
          var tx = s.t ? s.t[i] : (i / s.fs);
          if (tx < t0 || tx > t1 || !isFinite(s.y[i])) continue;
          ctx.beginPath(); ctx.arc(X(tx), Yf(s.y[i]), s.r || 2.8, 0, 6.283); ctx.fill();
        }
        return;
      }
      ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.6; ctx.globalAlpha = s.alpha !== undefined ? s.alpha : 1;
      ctx.setLineDash(s.dash || []); ctx.beginPath();
      var started = false;
      for (var k = 0; k < s.y.length; k++) {
        var tk = s.t ? s.t[k] : (k / s.fs);
        if (tk < t0 - 0.5 || tk > t1 + 0.5) continue;
        if (!isFinite(s.y[k])) { started = false; continue; }
        var px2 = X(tk), py2 = Yf(s.y[k]);
        if (!started) { ctx.moveTo(px2, py2); started = true; } else ctx.lineTo(px2, py2);
      }
      ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
    });
    if (o.badge) {
      ctx.font = "600 10.5px " + T.sans;
      var bw = ctx.measureText(o.badge.text).width + 12;
      ctx.fillStyle = o.badge.bg || "rgba(11,30,51,0.08)";
      ctx.fillRect(box.r - bw - 4, box.t + 4, bw, 18);
      ctx.fillStyle = o.badge.color || T.ink; ctx.textAlign = "right";
      ctx.fillText(o.badge.text, box.r - 10, box.t + 16);
    }
    ctx.restore();
  }

  // Horizontal closed-loop topology overview with live feedback-arc illumination.
  var SVG_TOPOLOGY =
    '<svg class="arch-topo-svg" viewBox="0 0 980 128" role="img" aria-label="Five-layer forward cascade with CO2 chemoreflex, sympathetic vasoconstriction, and baroreflex feedback loops">' +
      '<defs>' +
        '<marker id="tp-ink" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#475569"/></marker>' +
        '<marker id="tp-co2" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#6d4c9f"/></marker>' +
        '<marker id="tp-hr" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#b8322c"/></marker>' +
        '<marker id="tp-muted" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,1 L7,4 L0,7 Z" fill="#94a3b8"/></marker>' +
      '</defs>' +
      '<g class="tp-node"><rect x="10" y="42" width="164" height="46" rx="3" fill="#fffdf7" stroke="#c98a18" stroke-width="1.5"/><text x="92" y="61" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0b1e33">1. Neural drive</text><text x="92" y="77" text-anchor="middle" font-size="9.5" fill="#586577">P_mus(t), g(t), AR(1)</text></g>' +
      '<line x1="174" y1="65" x2="206" y2="65" stroke="#475569" stroke-width="1.4" marker-end="url(#tp-ink)"/>' +
      '<g class="tp-node"><rect x="208" y="42" width="164" height="46" rx="3" fill="#f0faf8" stroke="#007a70" stroke-width="1.5"/><text x="290" y="61" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0b1e33">2. Lung &amp; chest wall</text><text x="290" y="77" text-anchor="middle" font-size="9.5" fill="#586577">2-unit RC, Q(t), V(t)</text></g>' +
      '<line x1="372" y1="65" x2="404" y2="65" stroke="#475569" stroke-width="1.4" marker-end="url(#tp-ink)"/>' +
      '<g class="tp-node"><rect x="406" y="42" width="164" height="46" rx="3" fill="#f8f5fc" stroke="#6d4c9f" stroke-width="1.5"/><text x="488" y="61" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0b1e33">3. Gas &amp; BOLD</text><text x="488" y="77" text-anchor="middle" font-size="9.5" fill="#586577">PaCO\u2082, PaO\u2082/SpO\u2082, BOLD</text></g>' +
      '<line x1="570" y1="65" x2="602" y2="65" stroke="#475569" stroke-width="1.4" marker-end="url(#tp-ink)"/>' +
      '<g class="tp-node"><rect x="604" y="42" width="164" height="46" rx="3" fill="#fff5f5" stroke="#b8322c" stroke-width="1.5"/><text x="686" y="61" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0b1e33">4. Autonomic &amp; BP</text><text x="686" y="77" text-anchor="middle" font-size="9.5" fill="#586577">RSA, MAP, tone, ECG/PPG</text></g>' +
      '<line x1="768" y1="65" x2="800" y2="65" stroke="#475569" stroke-width="1.4" marker-end="url(#tp-ink)"/>' +
      '<g class="tp-node"><rect x="802" y="42" width="168" height="46" rx="3" fill="#fff7f2" stroke="#c8501c" stroke-width="1.5"/><text x="886" y="61" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0b1e33">5. Sensors &amp; inference</text><text x="886" y="77" text-anchor="middle" font-size="9.5" fill="#586577">Belt, Capno, B\u2080, Tier 2</text></g>' +
      '<path id="tpArcChemo" d="M488,42 L488,16 L92,16 L92,40" fill="none" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="4,3" marker-end="url(#tp-muted)"/>' +
      '<text id="tpLblChemo" x="290" y="12" text-anchor="middle" font-size="10" font-weight="600" fill="#64748b">CO\u2082 chemoreflex: PaCO\u2082(t \u2212 \u0394) \u2192 drive (off)</text>' +
      '<path id="tpArcVasc" d="M518,88 L518,112 L650,112 L650,90" fill="none" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="4,3" marker-end="url(#tp-muted)"/>' +
      '<text id="tpLblVasc" x="584" y="124" text-anchor="middle" font-size="9.5" font-weight="600" fill="#64748b">CO\u2082 vasoconstriction (off)</text>' +
      '<path id="tpArcBaro" d="M732,88 L732,112 L790,112 L790,65 L770,65" fill="none" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="4,3" marker-end="url(#tp-muted)"/>' +
      '<text id="tpLblBaro" x="760" y="124" text-anchor="middle" font-size="9.5" font-weight="600" fill="#64748b">Baroreflex MAP\u2194HR (off)</text>' +
    '</svg>';

  var OBS_MATRIX =
    '<div class="arch-obs">' +
      '<div class="arch-obs-title">Sensor observability &amp; HARP 0.6.0 tier</div>' +
      '<table><thead><tr><th>Sensor</th><th>Tier</th><th>P_mus</th><th>V/Q</th><th>Gas</th><th>BP/HR</th><th>Trap</th></tr></thead>' +
      '<tbody>' +
        '<tr><th>Airway</th><td class="tier-w" title="waveform_checked">W</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>RIP / belt</th><td class="tier-w" title="waveform_checked">W</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>Capnograph</th><td class="tier-w" title="waveform_checked">W</td><td class="no">\u2014</td><td class="part">~</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>SpO\u2082</th><td class="tier-w" title="waveform_checked (2.07 dB)">W</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>Arterial BP</th><td class="tier-w" title="waveform_checked">W</td><td class="part">~</td><td class="part">~</td><td class="part">~</td><td class="ok">\u2713</td><td class="part">~</td></tr>' +
        '<tr><th>ECG / PPG</th><td class="tier-w" title="waveform_checked">W</td><td class="part">~</td><td class="part">~</td><td class="part">~</td><td class="ok">\u2713</td><td class="ok">\u2713</td></tr>' +
        '<tr><th>MRI B\u2080</th><td class="tier-w" title="waveform_checked">W</td><td class="no">\u2014</td><td class="ok">\u2713</td><td class="no">\u2014</td><td class="no">\u2014</td><td class="ok">\u2713</td></tr>' +
      '</tbody></table>' +
      '<div class="arch-obs-key"><span><b>W</b> = waveform_checked in HARP</span><span>\u2713 direct \u00b7 ~ indirect</span></div>' +
    '</div>';

  var active = false, paused = false, speed = 1, stream = null;
  var liveClock = 0, lastTs = null, lastDraw = 0, dirty = true, ranges = {};

  function getLabParams() {
    var base = root.PhrenicLab ? root.PhrenicLab.liveParams() : C.liveParams("quiet_rest");
    return Object.assign({}, base, { fs: 50 });
  }
  function startStream() {
    stream = new Live(getLabParams());
    liveClock = 91; stream.advanceTo(liveClock);
    lastTs = null; ranges = {}; dirty = true;
  }
  function pushParam(updates) {
    if (root.PhrenicLab && root.PhrenicLab.setParams) root.PhrenicLab.setParams(updates);
    if (stream) Object.assign(stream.p, updates);
    syncLevers();
    dirty = true;
  }
  function syncFromLab() {
    var p = getLabParams();
    if (!stream || stream.seed !== p.seed) startStream();
    else stream.p = p;
    var meta = root.PhrenicLab ? root.PhrenicLab.meta() : { activePreset: "quiet_rest", label: "Lying at rest" };
    var sel = $("archPreset");
    if (sel) sel.value = C.isPreset(meta.activePreset) ? meta.activePreset : "custom";
    var badge = $("archLabBadge");
    if (badge) badge.textContent = "Synced to Lab: " + meta.label;
    syncLevers();
    updateParamPanels(p, null);
    dirty = true;
  }
  function setText(id, val) { var el = $(id); if (el) el.textContent = val; }

  function syncLevers() {
    if (!stream) return;
    var p = stream.p;
    function setL(id, val, txt) {
      var el = $(id); if (el) el.value = String(val);
      setText(id + "V", txt);
    }
    setL("alChemo", p.chemo_gain || 0, (p.chemo_gain || 0) === 0 ? "off" : f1(p.chemo_gain, 2) + " /mmHg");
    setL("alAr1", p.ar1_phi || 0, f1(p.ar1_phi || 0, 2));
    setL("alR1", p.resistance_cmh2o_s_l || 4, f1(p.resistance_cmh2o_s_l || 4, 1) + " cmH\u2082O\u00b7s/L");
    setL("alHet", p.ventilation_heterogeneity || 0, f1(p.ventilation_heterogeneity || 0, 2));
    setL("alVd", p.dead_space_l || 0.15, f1(p.dead_space_l || 0.15, 2) + " L");
    setL("alChemoD", p.chemo_delay_s || 4, f1(p.chemo_delay_s || 4, 1) + " s");
    setL("alBaro", p.baroreflex_gain_bpm_per_mmhg || 0, (p.baroreflex_gain_bpm_per_mmhg || 0) === 0 ? "off" : f1(p.baroreflex_gain_bpm_per_mmhg, 1) + " bpm/mmHg");
    setL("alVasc", p.symp_vasoconstriction_gain || 0, (p.symp_vasoconstriction_gain || 0) === 0 ? "off" : f1(p.symp_vasoconstriction_gain, 2) + " /mmHg");
    setL("alStiff", p.arterial_stiffness || 1, "\u00d7" + f1(p.arterial_stiffness || 1, 2));
    var clipV = p.belt_clip_quantile === null || p.belt_clip_quantile === undefined ? 1 : p.belt_clip_quantile;
    setL("alClip", clipV, clipV >= 0.999 ? "off" : "top " + Math.round((1 - clipV) * 100) + "%");
    setL("alTr", p.mri_tr_s || 1.5, f1(p.mri_tr_s || 1.5, 2) + " s");
    updateTopologyArcs(p);
  }

  function updateTopologyArcs(p) {
    function styleArc(arcId, lblId, on, col, marker, txt) {
      var a = $(arcId), l = $(lblId);
      if (a) {
        a.setAttribute("stroke", on ? col : "#94a3b8");
        a.setAttribute("stroke-width", on ? "2.1" : "1.3");
        a.setAttribute("stroke-dasharray", on ? "" : "4,3");
        a.setAttribute("marker-end", "url(#" + (on ? marker : "tp-muted") + ")");
      }
      if (l) { l.setAttribute("fill", on ? col : "#64748b"); l.textContent = txt; }
    }
    var cg = p.chemo_gain || 0, vg = p.symp_vasoconstriction_gain || 0, bg = p.baroreflex_gain_bpm_per_mmhg || 0;
    styleArc("tpArcChemo", "tpLblChemo", cg > 0, "#6d4c9f", "tp-co2",
      cg > 0 ? "CO\u2082 chemoreflex ACTIVE (gain " + f1(cg, 2) + ", delay " + f1(p.chemo_delay_s || 4, 1) + " s)" : "CO\u2082 chemoreflex: PaCO\u2082(t \u2212 \u0394) \u2192 drive (off)");
    styleArc("tpArcVasc", "tpLblVasc", vg > 0, "#6d4c9f", "tp-co2",
      vg > 0 ? "CO\u2082 vasoconstriction ON (" + f1(vg, 2) + ")" : "CO\u2082 vasoconstriction (off)");
    styleArc("tpArcBaro", "tpLblBaro", bg > 0, "#b8322c", "tp-hr",
      bg > 0 ? "Baroreflex ON (" + f1(bg, 1) + " bpm/mmHg)" : "Baroreflex MAP\u2194HR (off)");
  }

  function updateParamPanels(p, snap) {
    if (!snap) return;
    setText("alPmus", f1(snap.pmus, 1) + " cmH\u2082O");
    setText("alFlow", (snap.flow >= 0 ? "+" : "") + f1(snap.flow, 2) + " L/s");
    setText("alVol", f1(snap.vol, 2) + " L");
    setText("alPaco2", f1(snap.paco2, 1) + " mmHg");
    setText("alSpo2", Math.round(snap.spo2) + "% (" + Math.round(snap.pao2) + " mmHg)");
    setText("alBold", (snap.bold >= 0 ? "+" : "") + f1(snap.bold, 2) + "%");
    setText("alHr", f1(snap.hr, 1) + " bpm");
    setText("alMap", Math.round(snap.sbp) + "/" + Math.round(snap.dbp) + " (" + Math.round(snap.map) + ")");
    setText("alTone", "+" + Math.round(snap.tone * 100) + "%");
    setText("alClipNow", snap.clipped ? "CLIPPING" : "within rail");
    var clEl = $("alClipNow"); if (clEl) clEl.classList.toggle("warn", !!snap.clipped);
  }

  function runExperiment(id) {
    if (root.PhrenicLab && root.PhrenicLab.choosePreset) root.PhrenicLab.choosePreset(id === "narrow" ? "moderate_bronchoconstriction" : "quiet_rest");
    var updates = { chemo_gain: 0, chemo_delay_s: 4.0, baroreflex_gain_bpm_per_mmhg: 0, symp_vasoconstriction_gain: 0, arterial_stiffness: 1.0, belt_clip_quantile: null, mri_tr_s: 1.5, rate_bpm: 14 };
    var trig = null;
    if (id === "chemo") { updates.chemo_gain = 0.09; updates.chemo_delay_s = 4.0; trig = "co2step"; }
    else if (id === "narrow") { updates = { chemo_gain: 0, baroreflex_gain_bpm_per_mmhg: 0, symp_vasoconstriction_gain: 0 }; }
    else if (id === "autonomic") { updates.baroreflex_gain_bpm_per_mmhg = 1.2; updates.symp_vasoconstriction_gain = 0.06; updates.arterial_stiffness = 1.25; trig = "co2step"; }
    else if (id === "traps") { updates.belt_clip_quantile = 0.96; updates.mri_tr_s = 2.0; updates.rate_bpm = 22; trig = "hold"; }
    pushParam(updates);
    startStream();
    if (trig) {
      if (id === "traps") {
        stream.trigger("sigh"); liveClock += 7; stream.advanceTo(liveClock);
        stream.trigger("hold"); liveClock += 10; stream.advanceTo(liveClock);
      } else {
        stream.trigger(trig); liveClock += 12; stream.advanceTo(liveClock);
      }
    }
    var host = $("wsArchitecture");
    if (host) host.querySelectorAll("[data-aexp]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.aexp === id)); });
    if (paused) { paused = false; lastTs = null; $("archPause").textContent = "Pause"; }
    dirty = true;
  }

  function lever(id, label, min, max, step) {
    return '<div class="arch-lever"><div class="arch-lever-h"><label for="' + id + '">' + label + '</label><span id="' + id + 'V">\u2013</span></div>' +
      '<input id="' + id + '" type="range" min="' + min + '" max="' + max + '" step="' + step + '"></div>';
  }

  function buildMarkup() {
    var host = $("wsArchitecture");
    if (!host || host.dataset.built) return;
    host.dataset.built = "1";
    host.innerHTML =
      '<div class="arch-head">' +
        '<div class="arch-title"><h1>Mechanistic model architecture</h1><p class="arch-sub">Live five-layer closed-loop physiology from phrenic 0.6.0. Adjust any lever inline or run a mechanism demo to watch perturbations propagate and feed back.</p></div>' +
        '<div class="arch-controls">' +
          '<label class="arch-sel"><span>Preset</span><select id="archPreset">' + C.presetOptions() + '<option value="custom" disabled>Custom (from Lab)</option></select></label>' +
          '<button type="button" class="btn sm" id="archEditLab">Open in Lab \u2192</button>' +
          '<button type="button" class="btn sm" id="archPause">Pause</button>' +
          '<select id="archSpeed" aria-label="Playback speed"><option value="0.5">0.5\u00d7</option><option value="1" selected>1\u00d7</option><option value="2">2\u00d7</option></select>' +
        '</div>' +
      '</div>' +
      '<div class="arch-bar">' +
        '<div class="arch-exps" role="group" aria-label="Mechanism demos">' +
          '<span class="arch-trig-lbl">Mechanism demo:</span>' +
          '<button type="button" class="chip-btn" data-aexp="quiet" aria-pressed="true">Quiet rest</button>' +
          '<button type="button" class="chip-btn" data-aexp="chemo">CO\u2082 chemoreflex</button>' +
          '<button type="button" class="chip-btn" data-aexp="narrow">Airway narrowing</button>' +
          '<button type="button" class="chip-btn" data-aexp="autonomic">Baroreflex + tone</button>' +
          '<button type="button" class="chip-btn" data-aexp="traps">Belt &amp; MRI traps</button>' +
        '</div>' +
        '<div class="arch-triggers" role="group" aria-label="Inject live event">' +
          '<span class="arch-trig-lbl">Inject:</span>' +
          '<button type="button" class="chip-btn" data-aev="sigh">Sigh</button>' +
          '<button type="button" class="chip-btn" data-aev="hold">6 s hold</button>' +
          '<button type="button" class="chip-btn" data-aev="co2step">Inhaled CO\u2082</button>' +
          '<button type="button" class="chip-btn" data-aev="obstruct">OSA</button>' +
          '<button type="button" class="chip-btn" data-aev="loose">Loose strap</button>' +
        '</div>' +
      '</div>' +
      '<div class="arch-topo"><div class="arch-topo-inner">' + SVG_TOPOLOGY + '<div class="arch-topo-foot"><span class="arch-badge" id="archLabBadge">Synced to Lab</span><span>Solid return arcs light up whenever closed-loop feedback is active.</span></div></div></div>' +
      '<div class="arch-flow">' +
        '<section class="arch-layer tone-drive" aria-label="Layer 1: Neural drive and rhythm">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>1. Neural drive &amp; chemoreflex</h2><div class="arch-tags"><code class="arch-mod">drive.py</code><span class="arch-win tone-drive">90 s live</span></div></div>' +
            '<p class="arch-why">Generates inspiratory muscle pressure P_mus(t) with breath-to-breath persistence, slow drift, glottic closures, and optional closed-loop CO\u2082 drive rebound.</p>' +
            '<div class="arch-eq"><div>P<sub>mus</sub>(t), &nbsp;g(t) \u2208 [0, 1]</div><div>scale \u221d exp(k<sub>ch</sub>\u00b7[PaCO<sub>2</sub>(t\u2212\u0394) \u2212 set])</div></div>' +
            '<div class="arch-levers">' + lever("alChemo", "CO\u2082 chemoreflex gain", 0, 0.15, 0.01) + lever("alAr1", "Breath persistence AR(1) \u03c6", 0, 0.85, 0.05) + '</div>' +
            '<dl class="arch-kv"><div class="live-val full"><dt>Live P_mus</dt><dd id="alPmus">\u2013</dd></div></dl>' +
          '</div>' +
          '<div class="arch-stage"><canvas id="archC1"></canvas></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Phrenic effort P<sub>mus</sub>(t) &amp; glottic gate g(t) drive the lung units</span></div>' +
        '<section class="arch-layer tone-air" aria-label="Layer 2: Lung and chest-wall mechanics">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>2. Lung &amp; chest-wall mechanics</h2><div class="arch-tags"><code class="arch-mod">mechanics.py</code><span class="arch-win tone-air">12 s live</span></div></div>' +
            '<p class="arch-why">Solves nonlinear Rohrer-RC lung mechanics across fast and slow airway units, splitting total volume into ribcage and abdominal bands.</p>' +
            '<div class="arch-eq"><div>P<sub>mus</sub> = R<sub>eff</sub>(V, Q)\u00b7Q + R<sub>2</sub>|Q|Q + V/C</div><div>V<sub>rc</sub> + V<sub>ab</sub> = V<sub>fast</sub> + V<sub>slow</sub> = V</div></div>' +
            '<div class="arch-levers">' + lever("alR1", "Airway resistance R\u2081", 2, 14, 0.2) + lever("alHet", "2-unit heterogeneity", 0, 0.8, 0.05) + '</div>' +
            '<dl class="arch-kv"><div class="live-val"><dt>Live airflow Q</dt><dd id="alFlow">\u2013</dd></div><div class="live-val"><dt>Live volume V</dt><dd id="alVol">\u2013</dd></div></dl>' +
          '</div>' +
          '<div class="arch-stage arch-stage-b2"><div class="arch-cell"><canvas id="archC2Wave"></canvas></div><div class="arch-loops-pair"><div class="arch-cell"><canvas id="archC2FV"></canvas></div><div class="arch-cell"><canvas id="archC2KM"></canvas></div></div></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Fresh alveolar flow beyond dead space V<sub>D</sub> updates CO\u2082 and O\u2082 stores</span></div>' +
        '<section class="arch-layer tone-co2" aria-label="Layer 3: Gas exchange, SpO2 and cortical BOLD">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>3. Gas exchange, SpO\u2082 &amp; BOLD</h2><div class="arch-tags"><code class="arch-mod">gas.py / cardiopulm.py</code><span class="arch-win tone-co2">90 s live</span></div></div>' +
            '<p class="arch-why">Tracks two-pool alveolar/tissue CO\u2082 driving delayed cerebrovascular BOLD, alongside an alveolar O\u2082 store and 12 s delayed Severinghaus SpO\u2082.</p>' +
            '<div class="arch-eq"><div>V<sub>A</sub>\u00b7dP<sub>A</sub>/dt = P<sub>B</sub>[g<sub>b</sub>(P<sub>v</sub>\u2212P<sub>A</sub>) \u2212 Q\u0307<sub>f</sub>(P<sub>A</sub>\u2212P<sub>in</sub>)/P<sub>B</sub>]</div><div>SpO<sub>2</sub> = Severinghaus(PaO<sub>2</sub>, \u0394 = 12 s)</div></div>' +
            '<div class="arch-levers">' + lever("alVd", "Anatomical dead space V_D", 0.05, 0.30, 0.01) + lever("alChemoD", "Chemoreflex delay \u0394", 2, 14, 0.5) + '</div>' +
            '<dl class="arch-kv"><div class="live-val"><dt>Live PaCO\u2082</dt><dd id="alPaco2">\u2013</dd></div><div class="live-val"><dt>Live BOLD</dt><dd id="alBold">\u2013</dd></div><div class="live-val full"><dt>Live SpO\u2082 (PaO\u2082)</dt><dd id="alSpo2">\u2013</dd></div></dl>' +
          '</div>' +
          '<div class="arch-stage arch-grid-b4"><div class="arch-cell"><canvas id="archC3Co2"></canvas></div><div class="arch-cell"><canvas id="archC3O2"></canvas></div></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Volume V(t), effort P<sub>mus</sub>, and PaCO\u2082 couple into arterial pressure, vascular tone, and heart rate</span></div>' +
        '<section class="arch-layer tone-heart" aria-label="Layer 4: Autonomic vascular loop and cardiac coupling">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>4. Autonomic vascular &amp; cardiac</h2><div class="arch-tags"><code class="arch-mod">cardiopulm.py / sensors.py</code><span class="arch-win tone-heart">60 s + 5 s</span></div></div>' +
            '<p class="arch-why">Combines RSA, broadband VLF/LF Mayer waves, CO\u2082 sympathetic vasoconstriction, and an arterial baroreflex loop sharing one beat clock across ECG, BP, and PPG.</p>' +
            '<div class="arch-eq"><div>MAP = MAP<sub>0</sub>(1 + tone) + Windkessel(HR)</div><div>\u0394HR<sub>baro</sub> = \u2212G<sub>b</sub>\u00b7(MAP(t\u22121.75 s) \u2212 MAP<sub>0</sub>)</div></div>' +
            '<div class="arch-levers">' + lever("alBaro", "Baroreflex gain (MAP \u2192 HR)", 0, 2.0, 0.1) + lever("alVasc", "CO\u2082 vasoconstriction", 0, 0.10, 0.01) + lever("alStiff", "Arterial stiffness", 0.6, 2.2, 0.05) + '</div>' +
            '<dl class="arch-kv"><div class="live-val"><dt>Live HR</dt><dd id="alHr">\u2013</dd></div><div class="live-val"><dt>Vasc. tone</dt><dd id="alTone">\u2013</dd></div><div class="live-val full"><dt>Arterial BP (MAP)</dt><dd id="alMap">\u2013</dd></div></dl>' +
          '</div>' +
          '<div class="arch-stage arch-grid-b4"><div class="arch-cell"><canvas id="archC4HR"></canvas></div><div class="arch-cell"><canvas id="archC4BP"></canvas></div></div>' +
        '</section>' +
        '<div class="arch-arrow" aria-hidden="true"><i class="arr">\u2193</i><span>Shared physiological state x(t) \u2192 forward hardware operators H[x] &amp; Tier 2 hypothesis scoring</span></div>' +
        '<section class="arch-layer tone-alt" aria-label="Layer 5: Forward sensors, traps and hypothesis testing">' +
          '<div class="arch-spec">' +
            '<div class="arch-lhead"><h2>5. Forward sensors &amp; inference</h2><div class="arch-tags"><code class="arch-mod">sensors.py / hypotheses.py</code><span class="arch-win tone-alt">Native fs</span></div></div>' +
            '<p class="arch-why">Each instrument distorts the same latent breath differently. Forward equations let Tier 2 scoring test competing physical explanations on ambiguous flat segments.</p>' +
            '<div class="arch-levers">' + lever("alClip", "AC belt rail clip", 0.85, 1.0, 0.01) + lever("alTr", "MRI TR (volume spacing)", 0.6, 2.5, 0.05) + '</div>' +
            '<dl class="arch-kv"><div class="live-val full"><dt>AC belt status</dt><dd id="alClipNow">\u2013</dd></div></dl>' +
            OBS_MATRIX +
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
    host.querySelectorAll("[data-aexp]").forEach(function (b) {
      b.addEventListener("click", function () { runExperiment(b.dataset.aexp); });
    });
    host.querySelectorAll("[data-aev]").forEach(function (b) {
      b.addEventListener("click", function () {
        if (!stream) return;
        stream.trigger(b.dataset.aev);
        if (paused) { paused = false; lastTs = null; $("archPause").textContent = "Pause"; }
        dirty = true;
      });
    });

    function bindLever(id, key, transform) {
      var el = $(id);
      if (!el) return;
      el.addEventListener("input", function () {
        var v = Number(el.value);
        var u = {}; u[key] = transform ? transform(v) : v;
        pushParam(u);
      });
    }
    bindLever("alChemo", "chemo_gain");
    bindLever("alAr1", "ar1_phi");
    bindLever("alR1", "resistance_cmh2o_s_l");
    bindLever("alHet", "ventilation_heterogeneity");
    bindLever("alVd", "dead_space_l");
    bindLever("alChemoD", "chemo_delay_s");
    bindLever("alBaro", "baroreflex_gain_bpm_per_mmhg");
    bindLever("alVasc", "symp_vasoconstriction_gain");
    bindLever("alStiff", "arterial_stiffness");
    bindLever("alClip", "belt_clip_quantile", function (v) { return v >= 0.999 ? null : v; });
    bindLever("alTr", "mri_tr_s");
  }

  function drawAll() {
    if (!active || !stream) return;
    var dur = 90, win = stream.window(dur, 0.02), fs = win.fs, p = win.params;
    var hr = cardiacSeries(win), off = win.labelOffset || 0;
    var lastK = Math.max(0, win.n - 1);
    updateParamPanels(p, {
      pmus: win.pmus[lastK], flow: win.flow[lastK], vol: win.volume[lastK],
      paco2: win.paco2[lastK], bold: win.boldSig[lastK], spo2: win.spo2[lastK], pao2: win.pao2[lastK],
      hr: hr[lastK], sbp: win.bpSbp[lastK], dbp: win.bpDbp[lastK], map: win.bpMap[lastK],
      tone: win.vascularTone[lastK], clipped: win.clipped && win.clipped[lastK]
    });

    var envT = [], envV = [];
    (win.breaths || []).forEach(function (b) { envT.push(0.5 * (b.lo + b.hi) / fs); envV.push(b.pmus || 0); });
    var spans1 = [];
    (win.sighWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.alt[0], "Sigh"]); });
    (win.holdWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.ink, "Hold"]); });
    (win.obstructiveWindows || []).forEach(function (w) { spans1.push([w[0], w[1], T.alt[0], "OSA"]); });
    (win.co2Windows || []).forEach(function (w) { spans1.push([w[0], w[1], T.co2[0], "CO\u2082"]); });
    drawChart($("archC1"), {
      h: 196, t0: 0, t1: dur, labelOffset: off, steadyKey: "c1", includeZero: true,
      title: "Rhythm, slow drift & chemoreflex drive (90 s live)", xLabel: "Time (s)", yLabel: "P_mus (cmH\u2082O)", leftColor: T.drive[0],
      spans: spans1,
      series: [{ t: win.time, y: win.pmus, color: T.drive[0], width: 1.2 }, { t: envT, y: envV, color: T.ink, width: 1.5, dash: [4, 3] }],
      legend: [{ color: T.drive[0], label: "P_mus(t)" }, { color: T.ink, label: "Breath peak envelope", dash: [4, 3] }]
    }, ranges);

    drawChart($("archC2Wave"), {
      h: 162, t0: dur - 12, t1: dur, labelOffset: off, steadyKey: "c2w", rightAxis: true, includeZero: true,
      title: "Airflow Q(t) & phrenic effort P_mus(t) (12 s live)", xLabel: "Time (s)", yLabel: "Q (L/s)", yLabelR: "P_mus",
      leftColor: T.air[0], rightColor: T.drive[0],
      series: [{ t: win.time, y: win.flow, color: T.air[0], width: 1.7 }, { t: win.time, y: win.pmus, color: T.drive[0], width: 1.35, right: true }],
      legend: [{ color: T.air[0], label: "Airflow Q(t)" }, { color: T.drive[0], label: "Effort P_mus(t)" }]
    }, ranges);
    var done = (win.breaths || []).filter(function (b) { return b.hi > b.lo + 4; }).slice(-6);
    function makeLoopSegs(xs, ys, col) {
      var segs = done.map(function (b) { return { xs: xs, ys: ys, lo: b.lo, hi: b.hi, color: col, alpha: b.sigh ? 0.55 : 0.28, width: 1.1 }; });
      if (done.length) { var last = done[done.length - 1]; segs.push({ xs: xs, ys: ys, lo: last.lo, hi: last.hi, color: col, alpha: 1, width: 2.0 }); }
      return segs;
    }
    PL.loop($("archC2FV"), { height: 156, segments: makeLoopSegs(win.volume, win.flow, T.air[0]), xLabel: "Volume (L)", yLabel: "Flow (L/s)", xFromZero: true, zeroY: true, steady: [ranges, "a2fv_"] });
    PL.loop($("archC2KM"), { height: 156, segments: makeLoopSegs(win.ab, win.rc, T.belt[0]), xLabel: "Abdomen (L)", yLabel: "Ribcage (L)", xFromZero: true, yFromZero: true, steady: [ranges, "a2km_"] });

    drawChart($("archC3Co2"), {
      h: 196, t0: 0, t1: dur, labelOffset: off, steadyKey: "c3co2", rightAxis: true,
      title: "(a) Arterial PaCO\u2082 & delayed cortical BOLD (90 s)", xLabel: "Time (s)",
      yLabel: "PaCO\u2082 (mmHg)", yLabelR: "BOLD (%)", leftColor: T.co2[0], rightColor: T.air[0], spans: spans1,
      series: [{ t: win.time, y: win.paco2, color: T.co2[0], width: 1.7 }, { t: win.time, y: win.boldSig, color: T.air[0], width: 1.6, dash: [4, 2], right: true }],
      legend: [{ color: T.co2[0], label: "PaCO\u2082 (mmHg)" }, { color: T.air[0], label: "BOLD (%)", dash: [4, 2] }]
    }, ranges);
    drawChart($("archC3O2"), {
      h: 196, t0: 0, t1: dur, labelOffset: off, steadyKey: "c3o2", rightAxis: true, yLim: [88, 100.5],
      title: "(b) Delayed SpO\u2082 (12 s lag) & PaO\u2082", xLabel: "Time (s)",
      yLabel: "SpO\u2082 (%)", yLabelR: "PaO\u2082", leftColor: T.belt[0], rightColor: T.muted, spans: spans1,
      series: [
        { t: win.time, y: win.spo2True, color: T.belt[0], width: 1.7 },
        { t: win.time, y: win.spo2, color: T.belt[0], width: 1.1, dash: [2, 2], alpha: 0.7 },
        { t: win.time, y: win.pao2, color: T.muted, width: 1.2, right: true }
      ],
      legend: [{ color: T.belt[0], label: "SpO\u2082 (%)" }, { color: T.muted, label: "PaO\u2082 (mmHg)" }]
    }, ranges);

    drawChart($("archC4HR"), {
      h: 196, t0: dur - 60, t1: dur, labelOffset: off, steadyKey: "c4hr", rightAxis: true,
      title: "(a) Heart rate & Mean Arterial Pressure (60 s)", xLabel: "Time (s)",
      yLabel: "HR (bpm)", yLabelR: "MAP (mmHg)", leftColor: T.heart[0], rightColor: T.belt[0], spans: spans1,
      series: [{ t: win.time, y: hr, color: T.heart[0], width: 1.6 }, { t: win.time, y: win.bpMap, color: T.belt[0], width: 1.5, dash: [4, 2], right: true }],
      legend: [{ color: T.heart[0], label: "HR (bpm)" }, { color: T.belt[0], label: "MAP (mmHg)", dash: [4, 2] }]
    }, ranges);
    drawChart($("archC4BP"), {
      h: 196, t0: dur - 5, t1: dur, labelOffset: off, steadyKey: "c4bp", rightAxis: true,
      title: "(b) Beat-level Arterial BP & Finger PPG (5 s)", xLabel: "Time (s)",
      yLabel: "BP (mmHg)", yLabelR: "PPG (a.u.)", leftColor: T.heart[0], rightColor: T.air[0],
      series: [{ t: win.time, y: win.bp, color: T.heart[0], width: 1.5 }, { t: win.time, y: win.ppg, color: T.air[0], width: 1.4, right: true }],
      legend: [{ color: T.heart[0], label: "BP (mmHg)" }, { color: T.air[0], label: "PPG" }]
    }, ranges);

    var t5a = dur - 24;
    var bNorm = new Float64Array(win.n), vNorm = new Float64Array(win.n);
    var bMin = Infinity, bMax = -Infinity, vMin = Infinity, vMax = -Infinity, i;
    for (i = Math.floor(t5a * fs); i < win.n; i++) {
      if (win.belt[i] < bMin) bMin = win.belt[i]; if (win.belt[i] > bMax) bMax = win.belt[i];
      if (win.volume[i] < vMin) vMin = win.volume[i]; if (win.volume[i] > vMax) vMax = win.volume[i];
    }
    var bR = Math.max(1e-4, bMax - bMin), vR = Math.max(1e-4, vMax - vMin);
    for (i = 0; i < win.n; i++) { bNorm[i] = (win.belt[i] - bMin) / bR; vNorm[i] = (win.volume[i] - vMin) / vR; }
    var clipSpans = [], cStart = -1;
    for (i = 0; i <= win.n; i++) {
      var cl = i < win.n && win.clipped && win.clipped[i];
      if (cl && cStart < 0) cStart = i;
      if (!cl && cStart >= 0) { clipSpans.push([cStart / fs, i / fs, T.alt[0], "Clip"]); cStart = -1; }
    }
    (win.looseWindows || []).forEach(function (w) { clipSpans.push([w[0], w[1], T.alt[0], "Loose"]); });
    (win.holdWindows || []).forEach(function (w) { clipSpans.push([w[0], w[1], T.ink, "Hold"]); });
    drawChart($("archC5a"), {
      h: 162, t0: t5a, t1: dur, labelOffset: off, steadyKey: "c5a",
      title: "(a) AC scanner belt vs true volume", xLabel: "Time (s)", yLabel: "Norm.",
      leftColor: T.belt[0], spans: clipSpans, yLim: [-0.08, 1.12],
      series: [{ t: win.time, y: vNorm, color: "#94a3b8", width: 1.2, dash: [3, 2] }, { t: win.time, y: bNorm, color: T.belt[0], width: 1.6 }],
      legend: [{ color: T.belt[0], label: "AC belt" }, { color: "#94a3b8", label: "True V(t)", dash: [3, 2] }]
    }, ranges);
    drawChart($("archC5b"), {
      h: 162, t0: dur - 18, t1: dur, labelOffset: off, steadyKey: "c5b", includeZero: true,
      title: "(b) Dynamic CO\u2082 capnogram (tracks PaCO\u2082)", xLabel: "Time (s)", yLabel: "mmHg", leftColor: T.co2[0],
      series: [{ t: win.time, y: win.capno, color: T.co2[0], width: 1.6 }],
      legend: [{ color: T.co2[0], label: "Capnogram" }]
    }, ranges);
    var nyqBpm = 30 / Math.max(0.1, p.mri_tr_s || 1.5);
    var aliased = (p.rate_bpm || 14) > nyqBpm;
    drawChart($("archC5c"), {
      h: 162, t0: dur - 24, t1: dur, labelOffset: off, steadyKey: "c5c",
      title: "(c) MRI \u0394B\u2080 (TR = " + f1(p.mri_tr_s, 2) + " s)", xLabel: "Time (s)", yLabel: "PE (mm)", leftColor: T.air[0],
      badge: { text: aliased ? "ALIASED (> " + f1(nyqBpm, 0) + " /min)" : "Nyquist OK (" + f1(nyqBpm, 0) + " /min)",
        color: aliased ? T.alt[0] : T.air[0], bg: aliased ? "rgba(200,80,28,0.12)" : "rgba(0,122,112,0.10)" },
      series: [
        { t: win.mriSubTime, y: win.mriSub, color: T.air[0], width: 1.4 },
        { t: win.mriVolTime, y: win.mriVol, color: T.alt[0], width: 1.2, dash: [3, 2] },
        { t: win.mriVolTime, y: win.mriVol, color: T.alt[0], dots: true, r: 3.1 }
      ],
      legend: [{ color: T.air[0], label: "Sub-TR" }, { color: T.alt[0], label: "Volume TR", dots: true }]
    }, ranges);

    var flatEv = null, evKind = null;
    if (win.holdWindows && win.holdWindows.length) { flatEv = win.holdWindows[win.holdWindows.length - 1]; evKind = "hold"; }
    if (win.looseWindows && win.looseWindows.length) {
      var lw = win.looseWindows[win.looseWindows.length - 1];
      if (!flatEv || lw[0] > flatEv[0]) { flatEv = lw; evKind = "loose"; }
    }
    var segT, segY, hypTitle, badgeObj;
    if (flatEv && flatEv[1] - flatEv[0] >= 1.0) {
      var i0 = clamp(Math.floor(flatEv[0] * fs), 0, win.n - 2), i1 = clamp(Math.ceil(flatEv[1] * fs), i0 + 6, win.n - 1);
      segY = win.belt.subarray(i0, i1 + 1);
      segT = new Float64Array(segY.length);
      for (i = 0; i < segY.length; i++) segT[i] = i / fs;
      var sc = I.scoreAcFlatHypotheses(segY, fs, p.ac_highpass_hz || 0.05);
      var wName = sc.winner === "peak_hold" ? "Peak hold" : sc.winner === "trough_hold" ? "Trough hold" : "Loose strap";
      var pWin = Math.round(sc.posterior[sc.winner] * 100);
      hypTitle = "(d) Tier 2 AC-belt test (" + (evKind === "hold" ? "live hold" : "live loose strap") + ")";
      badgeObj = { text: wName + " (" + pWin + "%)", color: sc.winner === "loose_strap" ? T.alt[0] : T.air[0], bg: sc.winner === "loose_strap" ? "rgba(200,80,28,0.12)" : "rgba(0,122,112,0.12)" };
      drawChart($("archC5d"), {
        h: 162, t0: 0, t1: segT[segT.length - 1], title: hypTitle, xLabel: "Seconds into flat segment", yLabel: "AC belt",
        leftColor: T.belt[0], badge: badgeObj,
        series: [
          { t: segT, y: segY, color: T.ink, width: 2.0 },
          { t: segT, y: sc.peakPred, color: T.air[0], width: 1.3, dash: [4, 2] },
          { t: segT, y: sc.constPred, color: T.alt[0], width: 1.3, dash: [2, 2] }
        ],
        legend: [{ color: T.ink, label: "Observed" }, { color: T.air[0], label: "Hold decay", dash: [4, 2] }, { color: T.alt[0], label: "Loose freeze", dash: [2, 2] }]
      });
    } else {
      var nRef = 60, tauRef = 1 / (2 * Math.PI * Math.max(0.005, p.ac_highpass_hz || 0.05));
      segT = new Float64Array(nRef);
      var holdC = new Float64Array(nRef), looseC = new Float64Array(nRef);
      for (i = 0; i < nRef; i++) { segT[i] = i * 0.1; holdC[i] = Math.exp(-segT[i] / tauRef); looseC[i] = 1.0; }
      drawChart($("archC5d"), {
        h: 162, t0: 0, t1: 6, yLim: [-0.08, 1.18],
        title: "(d) Tier 2 AC-belt model (inject Hold or Loose)", xLabel: "Flat duration (s)", yLabel: "Norm. belt",
        leftColor: T.belt[0],
        badge: { text: "\u03c4 = " + f1(tauRef, 1) + " s (HP " + f1(p.ac_highpass_hz || 0.05, 2) + " Hz)", color: T.muted, bg: "rgba(11,30,51,0.06)" },
        series: [
          { t: segT, y: holdC, color: T.air[0], width: 1.8 },
          { t: segT, y: looseC, color: T.alt[0], width: 1.6, dash: [4, 3] }
        ],
        legend: [{ color: T.air[0], label: "True hold (exp decay)" }, { color: T.alt[0], label: "Loose strap (flat)", dash: [4, 3] }]
      });
    }
  }

  function frame(ts) {
    if (!active) return;
    if (!paused && stream) {
      if (lastTs !== null) { liveClock += Math.min(0.1, (ts - lastTs) / 1000) * speed; stream.advanceTo(liveClock); dirty = true; }
      lastTs = ts;
    }
    if (dirty && ts - lastDraw >= 32) { dirty = false; lastDraw = ts; drawAll(); }
  }

  App.register("architecture", {
    title: "Architecture",
    activate: function (params) {
      active = true; buildMarkup(); syncFromLab();
      if (params && params.exp) runExperiment(params.exp);
      dirty = true; drawAll();
    },
    deactivate: function () { active = false; lastTs = null; },
    frame: frame,
    resize: function () { ranges = {}; dirty = true; drawAll(); },
    hash: function () { return {}; }
  });
})(window);
