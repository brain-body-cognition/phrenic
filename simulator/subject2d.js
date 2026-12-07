/*
 * Neutral, inclusive translucent 2D Subject views with live internal physiology.
 * - scene === 'lab': upright front-facing figure where any of the 15 sensors snap on/off
 *   from the Lab checkboxes (MRI bore and MEG dewar appear as environments).
 * - scene === 'pulmonary' | 'sleep' | 'mri' | 'bedside' | 'wearables': five contextual Explore
 *   scenes (seated spirometry, supine PSG, supine MRI side view, overhead bedside, seated wearables).
 * Anatomy comes from subject2d-body.js; every moving part follows the live stream frame.
 */
(function (root) {
  "use strict";
  var B = root.PhrenicBody2D, T = root.PhrenicTheme, el = B.el, sm = B.smooth;
  function tc(tone) { return T && tone ? T.on(tone, true) : "#cbd5e1"; }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function sc(ax, ay, sx, sy) { return "translate(" + ax + "," + ay + ") scale(" + sx.toFixed(4) + "," + sy.toFixed(4) + ") translate(" + (-ax) + "," + (-ay) + ")"; }

  function addDefs(svg) {
    var defs = el("defs", {}, svg);
    var gBody = el("linearGradient", { id: "subBody", x1: "0", y1: "0", x2: "1", y2: "1" }, defs);
    el("stop", { offset: "0%", "stop-color": "#9fd0f0", "stop-opacity": "0.27" }, gBody);
    el("stop", { offset: "55%", "stop-color": "#3a6385", "stop-opacity": "0.13" }, gBody);
    el("stop", { offset: "100%", "stop-color": "#96cbe9", "stop-opacity": "0.23" }, gBody);
    var gBore = el("radialGradient", { id: "subBore", cx: "50%", cy: "50%", r: "50%" }, defs);
    el("stop", { offset: "72%", "stop-color": "#1b3552", "stop-opacity": "0" }, gBore);
    el("stop", { offset: "88%", "stop-color": "#6089ad", "stop-opacity": "0.32" }, gBore);
    el("stop", { offset: "96%", "stop-color": "#d8e7f4", "stop-opacity": "0.6" }, gBore);
    el("stop", { offset: "100%", "stop-color": "#23405f", "stop-opacity": "0.2" }, gBore);
    var gHouse = el("linearGradient", { id: "subHousing", x1: "0", y1: "0", x2: "0", y2: "1" }, defs);
    el("stop", { offset: "0%", "stop-color": "#2b4c6e", "stop-opacity": "0.9" }, gHouse);
    el("stop", { offset: "100%", "stop-color": "#173049", "stop-opacity": "0.9" }, gHouse);
    var mk = el("marker", { id: "subB0Arr", viewBox: "0 0 8 8", refX: "6", refY: "4", markerWidth: "5", markerHeight: "5", orient: "auto" }, defs);
    el("path", { d: "M0,1 L7,4 L0,7 Z", fill: "#01cfba" }, mk);
    var mkF = el("marker", { id: "subFlowArr", viewBox: "0 0 8 8", refX: "6", refY: "4", markerWidth: "5", markerHeight: "5", orient: "auto" }, defs);
    el("path", { d: "M0,1 L7,4 L0,7 Z", fill: "#5eead4" }, mkF);
  }
  function addCallouts(parent, specs) {
    var g = el("g", { class: "sub-labels" }, parent), map = {};
    specs.forEach(function (sp) {
      var item = el("g", {}, g), col = tc(sp.tone);
      el("line", { x1: String(sp.x1), y1: String(sp.y1), x2: String(sp.x2), y2: String(sp.y2), stroke: col, "stroke-width": "1.2", "stroke-opacity": sp.tone ? "0.85" : "0.65" }, item);
      el("circle", { cx: String(sp.x1), cy: String(sp.y1), r: "2.8", fill: sp.tone ? col : "#fff", stroke: "#0b1e33", "stroke-width": "0.8" }, item);
      var tx = el("text", { x: String(sp.x2 + (sp.anchor === "start" ? 4 : -4)), y: String(sp.y2 + 3.5), "text-anchor": sp.anchor, fill: sp.tone ? col : "#dce6f0", "font-size": "11", "font-family": "IBM Plex Sans, system-ui, sans-serif", "font-weight": "600" }, item);
      tx.textContent = sp.text;
      if (sp.key) map[sp.key] = item;
    });
    return { g: g, map: map };
  }
  function nervePulses(st) {
    st.pulses = [];
    st.nerves.forEach(function (n) {
      for (var k = 0; k < 2; k++) st.pulses.push({ nerve: n, k: k, dot: el("circle", { r: String(st.pulseR), fill: "#fff3c4", opacity: "0" }, n.parentNode) });
    });
  }
  function finish(st) { nervePulses(st); st.body.set(st.outline(0, 0)); return st; }
  function corrugate(g, x0, x1, y0, y1, step) {
    for (var x = x0; x <= x1; x += step) el("line", { x1: String(x), y1: String(y0), x2: String(x), y2: String(y1), stroke: "#64748b", "stroke-width": "1.1" }, g);
  }

  // ------------------------------------------------------------------
  // Front-view scenes: Lab (all sensors), overhead Bedside, seated Wearables.
  // ------------------------------------------------------------------
  function buildFront(svg, variant) {
    svg.setAttribute("viewBox", "0 0 400 440");
    svg.innerHTML = ""; addDefs(svg);
    var g = el("g", { transform: "translate(20,0)" }, svg), cx = 180, st = { scene: variant };
    var envMri = el("g", {}, g), envMeg = el("g", {}, g);
    if (variant === "lab") {
      el("circle", { cx: "180", cy: "206", r: "168", fill: "url(#subBore)", stroke: "#9ec0db", "stroke-width": "2", "stroke-opacity": "0.5" }, envMri);
      el("circle", { cx: "180", cy: "206", r: "148", fill: "none", stroke: "#cde3f4", "stroke-width": "1.1", "stroke-opacity": "0.35" }, envMri);
      st.b0Group = el("g", { opacity: "0.8" }, envMri);
      [138, 160, 200, 222].forEach(function (x) { el("line", { x1: String(x), y1: "196", x2: String(x), y2: "48", stroke: "#01cfba", "stroke-width": "1.5", "stroke-dasharray": "4,3", "marker-end": "url(#subB0Arr)" }, st.b0Group); });
      el("path", { d: "M120,122 C116,44 148,16 180,16 C212,16 244,44 240,122 L232,132 L128,132 Z", fill: "#dce7f1", "fill-opacity": "0.16", stroke: "#a8c4dc", "stroke-width": "1.6" }, envMeg);
      el("rect", { x: "156", y: "0", width: "48", height: "18", rx: "4", fill: "#dce7f1", "fill-opacity": "0.2", stroke: "#a8c4dc", "stroke-width": "1.3" }, envMeg);
    } else if (variant === "bedside") {
      el("rect", { x: "62", y: "14", width: "236", height: "450", rx: "18", fill: "#142a42", stroke: "#3e6184", "stroke-width": "1.3" }, g);
      el("rect", { x: "112", y: "20", width: "136", height: "100", rx: "28", fill: "#1f3d5c", stroke: "#5378a0", "stroke-width": "1.1" }, g);
    } else {
      el("path", { d: "M92,170 Q92,148 114,148 L246,148 Q268,148 268,170 L268,452 L92,452 Z", fill: "#15304b", stroke: "#3b5d80", "stroke-width": "1.3" }, g);
      el("path", { d: "M106,184 L254,184", stroke: "#3b5d80", "stroke-width": "1", "stroke-opacity": "0.6" }, g);
    }
    st.body = B.glassBody(g, "sbClip");
    st.outline = function (rc, ab) { return B.frontOutline(cx, rc, ab); };
    Object.assign(st, B.frontAnatomy(g, cx));
    if (variant === "bedside") {
      var blanket = el("g", {}, g);
      el("path", { d: "M112,346 C140,334 220,334 248,346 L252,456 L108,456 Z", fill: "#27496b", "fill-opacity": "0.86", stroke: "#5a84ad", "stroke-width": "1.2" }, blanket);
      el("path", { d: "M116,358 C150,350 210,350 244,358", fill: "none", stroke: "#7fa6cc", "stroke-width": "1", "stroke-opacity": "0.5" }, blanket);
    }

    var sFlow = el("g", {}, g);
    el("path", { d: "M175,85 L185,85 L184,94 L176,94 Z", fill: "#7dd3fc", stroke: "#e0f2fe", "stroke-width": "1" }, sFlow);
    el("rect", { x: "172", y: "103", width: "16", height: "10", rx: "3", fill: "#f8fafc", stroke: "#01cfba", "stroke-width": "1.3" }, sFlow);
    el("path", { d: "M188,108 L199,108", stroke: "#e2e8f0", "stroke-width": "5" }, sFlow);
    el("rect", { x: "198", y: "100", width: "22", height: "16", rx: "3", fill: "#ffffff", stroke: "#007a70", "stroke-width": "1.4" }, sFlow);
    el("path", { d: "M220,108 C232,108 238,116 238,128 L238,162", fill: "none", stroke: "#e2e8f0", "stroke-width": "5", "stroke-linecap": "round" }, sFlow);
    var sNasal = el("g", {}, g);
    el("path", { d: "M143,90 C148,101 166,103 175,100.5 L185,100.5 C194,103 212,101 217,90 M217,90 C226,106 212,138 186,150 M143,90 C134,106 148,138 174,150", fill: "none", stroke: "#a8efe7", "stroke-width": "2", "stroke-linecap": "round" }, sNasal);
    el("rect", { x: "174", y: "97", width: "12", height: "5", rx: "2", fill: tc("air"), stroke: "#fff", "stroke-width": "0.8" }, sNasal);
    var sTherm = el("g", {}, g);
    el("rect", { x: "175", y: "101", width: "10", height: "6", rx: "2", fill: "#56b8ae", stroke: "#fff", "stroke-width": "0.9" }, sTherm);
    el("path", { d: "M180,107 L180,116 C182,138 196,156 204,168", fill: "none", stroke: "#5eead4", "stroke-width": "1.3" }, sTherm);
    var sCapno = el("g", {}, g);
    el("path", { d: "M183,99 C200,102 214,104 220,118 L228,176", fill: "none", stroke: tc("co2"), "stroke-width": "2", "stroke-dasharray": "5,2" }, sCapno);
    el("circle", { cx: "183", cy: "99", r: "3.2", fill: tc("co2"), stroke: "#0b1e33", "stroke-width": "0.8" }, sCapno);
    var sBands = el("g", {}, g), ripChest = el("g", {}, sBands), ripAbd = el("g", {}, sBands);
    el("rect", { x: "110", y: "216", width: "140", height: "14", rx: "3", fill: "#2b5d8a", "fill-opacity": "0.88", stroke: tc("belt"), "stroke-width": "1.3" }, ripChest);
    el("rect", { x: "170", y: "214", width: "20", height: "18", rx: "3", fill: "#1e293b", stroke: tc("belt"), "stroke-width": "1.1" }, ripChest);
    el("rect", { x: "120", y: "300", width: "120", height: "14", rx: "3", fill: "#2b5d8a", "fill-opacity": "0.78", stroke: tc("belt"), "stroke-width": "1.3" }, ripAbd);
    el("rect", { x: "170", y: "298", width: "20", height: "18", rx: "3", fill: "#1e293b", stroke: tc("belt"), "stroke-width": "1.1" }, ripAbd);
    var sBelt = el("g", {}, g);
    st.beltRect = el("rect", { x: "113", y: "266", width: "134", height: "16", rx: "5", fill: "#cbd5e1", "fill-opacity": "0.88", stroke: tc("belt"), "stroke-width": "1.6" }, sBelt);
    corrugate(sBelt, 122, 240, 267, 281, 9);
    el("rect", { x: "170", y: "263", width: "20", height: "22", rx: "3", fill: "#1e3a5f", stroke: tc("belt"), "stroke-width": "1.3" }, sBelt);
    el("path", { d: "M247,274 C285,274 298,290 298,320 L298,440", fill: "none", stroke: tc("belt"), "stroke-width": "3.2", "stroke-opacity": "0.8", "stroke-linecap": "round" }, sBelt);
    var sEcg = el("g", {}, g);
    [[130, 178], [230, 178], [222, 318]].forEach(function (pt) {
      el("path", { d: "M" + pt[0] + "," + pt[1] + " Q180,330 180,380", fill: "none", stroke: tc("heart"), "stroke-width": "1.2", opacity: "0.7" }, sEcg);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "7", fill: "#f8fafc", stroke: tc("heart"), "stroke-width": "1.4" }, sEcg);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "3.2", fill: tc("heart") }, sEcg);
    });
    var sImp = el("g", {}, g);
    [[114, 248], [246, 248]].forEach(function (pt) {
      el("rect", { x: String(pt[0] - 6), y: String(pt[1] - 12), width: "12", height: "24", rx: "4", fill: "#e2e8f0", stroke: tc("belt"), "stroke-width": "1.5" }, sImp);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "3", fill: "#2b5d8a" }, sImp);
    });
    var sPpg = el("g", {}, g);
    el("rect", { x: "246", y: "405", width: "19", height: "27", rx: "6", fill: "#f8fafc", stroke: tc("heart"), "stroke-width": "1.6" }, sPpg);
    el("path", { d: "M255.5,432 L255.5,446", stroke: tc("heart"), "stroke-width": "2.2", "stroke-opacity": "0.75" }, sPpg);
    st.ppgLed = el("circle", { cx: "255.5", cy: "418", r: "4.2", fill: tc("heart") }, sPpg);
    var sMegCoils = el("g", {}, g);
    [[180, 54], [160, 60], [200, 60]].forEach(function (pt) { el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "3.4", fill: "#38bdf8", stroke: "#fff", "stroke-width": "1" }, sMegCoils); });

    var specs = [
      { key: "meg", x1: 126, y1: 96, x2: 70, y2: 60, text: "MEG dewar", anchor: "end" },
      { key: "mri", x1: 264, y1: 61, x2: 284, y2: 40, text: "MRI bore / B\u2080", anchor: "start", tone: "air" },
      { key: "nasal", x1: 216, y1: 92, x2: 268, y2: 74, text: "Nasal cannula", anchor: "start", tone: "air" },
      { key: "flow", x1: 220, y1: 106, x2: 268, y2: 96, text: "Spirometer", anchor: "start", tone: "air" },
      { key: "therm", x1: 185, y1: 104, x2: 268, y2: 118, text: "Thermistor", anchor: "start", tone: "air" },
      { key: "capno", x1: 222, y1: 132, x2: 268, y2: 140, text: variant === "bedside" ? "Nasal CO\u2082 line" : "CO\u2082 line", anchor: "start", tone: "co2" },
      { key: "ecg", x1: 230, y1: 178, x2: 268, y2: 170, text: "3-lead ECG", anchor: "start", tone: "heart" },
      { key: "ppg", x1: 265, y1: 418, x2: 284, y2: 402, text: variant === "lab" ? "PPG" : "Finger PPG", anchor: "start", tone: "heart" },
      { key: "effort", x1: 167, y1: 168, x2: 70, y2: 150, text: "Phrenic drive", anchor: "end", tone: "drive" },
      { key: "bands", x1: 110, y1: 223, x2: 70, y2: 210, text: "RIP bands", anchor: "end", tone: "belt" },
      { key: "imped", x1: 112, y1: 250, x2: 70, y2: 242, text: "Impedance", anchor: "end", tone: "belt" },
      { key: "belt", x1: 113, y1: 274, x2: 70, y2: 274, text: "MRI belt", anchor: "end", tone: "belt" }
    ];
    if (variant === "wearables") {
      var watch = el("g", {}, g);
      el("rect", { x: "112", y: "236", width: "136", height: "11", rx: "3", fill: "#1e293b", "fill-opacity": "0.9", stroke: tc("heart"), "stroke-width": "1.2" }, watch);
      el("rect", { x: "166", y: "232", width: "28", height: "19", rx: "5", fill: "#334155", stroke: tc("heart"), "stroke-width": "1.5" }, watch);
      el("rect", { x: "246", y: "357", width: "28", height: "10", rx: "3", fill: "#1e293b", stroke: tc("heart"), "stroke-width": "1.1" }, watch);
      el("rect", { x: "250", y: "351", width: "20", height: "22", rx: "5", fill: "#0f172a", stroke: tc("heart"), "stroke-width": "1.4" }, watch);
      st.watchLed = el("circle", { cx: "260", cy: "362", r: "3", fill: tc("heart") }, watch);
      specs.push({ x1: 112, y1: 241, x2: 70, y2: 226, text: "ECG chest strap", anchor: "end", tone: "heart" });
      specs.push({ x1: 274, y1: 362, x2: 290, y2: 346, text: "Smartwatch", anchor: "start", tone: "heart" });
    }
    var c = addCallouts(g, specs);
    st.labelsG = c.g; st.labelEls = c.map;
    st.rips = [
      { el: ripChest, fn: function (rc) { return sc(180, 223, 1 + 0.045 * rc, 1); } },
      { el: ripAbd, fn: function (rc, ab) { return sc(180, 307, 1 + 0.05 * ab, 1); } }
    ];
    st.groups = { flow: [sFlow], nasal: [sNasal], therm: [sTherm], capno: [sCapno], bands: [sBands], belt: [sBelt], ecg: [sEcg], imped: [sImp], ppg: [sPpg], mri: [envMri], meg: [envMeg, sMegCoils] };
    return finish(st);
  }

  // ------------------------------------------------------------------
  // Profile scenes share one sagittal figure drawn in head units.
  // ------------------------------------------------------------------
  function profileScene(svg, vb, H, ox, oy, supine, scene) {
    svg.setAttribute("viewBox", vb);
    svg.innerHTML = ""; addDefs(svg);
    var m = supine ? [0, -H, H, 0, ox, oy] : [H, 0, 0, H, ox, oy];
    return {
      scene: scene,
      P: function (x, y) { return [m[0] * x + m[2] * y + m[4], m[1] * x + m[3] * y + m[5]]; },
      matrix: "matrix(" + m.join(",") + ")"
    };
  }
  function profileBody(st, svg, seated, anatOpts) {
    var fig = el("g", { transform: st.matrix }, svg);
    st.body = B.glassBody(fig, "sbClip");
    st.outline = function (rc, ab) { return B.profileOutline(seated, rc, ab); };
    Object.assign(st, B.profileAnatomy(fig, anatOpts));
    return fig;
  }
  function band(fig, y, back, front, fill, line) {
    var g = el("g", {}, fig);
    el("rect", { x: String(back), y: String(y), width: String(front - back), height: "0.17", rx: "0.02", fill: fill, "fill-opacity": "0.84", stroke: line, "stroke-width": "1.2" }, g);
    el("rect", { x: String(front - 0.08), y: String(y - 0.012), width: "0.13", height: "0.194", rx: "0.02", fill: "#0f172a", stroke: line, "stroke-width": "1.1" }, g);
    return g;
  }

  function buildPulmonary(svg) {
    var st = profileScene(svg, "0 0 380 420", 60, 128, 30, false, "pulmonary"), P = st.P;
    var chair = el("g", {}, svg);
    el("rect", { x: "86", y: "144", width: "13", height: "131", rx: "5", fill: "#182f49", stroke: "#4b6c8f", "stroke-width": "1.2" }, chair);
    el("rect", { x: "92", y: "275", width: "134", height: "10", rx: "4", fill: "#1d3854", stroke: "#4b6c8f", "stroke-width": "1.2" }, chair);
    el("path", { d: "M100,285 L100,383 M218,285 L218,383", stroke: "#4b6c8f", "stroke-width": "3", "stroke-linecap": "round" }, chair);
    el("path", { d: "M30,384 L360,384", stroke: "#36577a", "stroke-width": "1.2" }, chair);
    var fig = profileBody(st, svg, true);
    var dev = el("g", {}, fig);
    el("path", { d: "M0.47,0.53 L0.565,0.55 L0.555,0.62 L0.48,0.61 Z", fill: "#7dd3fc", stroke: "#e0f2fe", "stroke-width": "1" }, dev);
    el("rect", { x: "0.43", y: "0.67", width: "0.38", height: "0.095", rx: "0.03", fill: "#f8fafc", stroke: "#01cfba", "stroke-width": "1.4" }, dev);
    el("rect", { x: "0.93", y: "0.84", width: "0.14", height: "1.04", rx: "0.05", fill: "#f1f5f9", stroke: "#64748b", "stroke-width": "1.3" }, dev);
    el("rect", { x: "0.8", y: "0.6", width: "0.42", height: "0.24", rx: "0.04", fill: "#e2e8f0", stroke: "#007a70", "stroke-width": "1.5" }, dev);
    [0.96, 1.0, 1.04].forEach(function (x) { el("line", { x1: String(x), y1: "0.63", x2: String(x), y2: "0.81", stroke: "#94a3b8", "stroke-width": "1" }, dev); });
    B.glassLimb(fig, B.limb([[-0.04, 1.48], [0.03, 2.6], [0.8, 1.98], [0.93, 1.8]], [0.165, 0.11, 0.085, 0.1]));
    var a = P(1.26, 0.72);
    el("path", { d: "M195,66 C240,56 300,80 300,140 L300,383", fill: "none", stroke: tc("co2"), "stroke-width": "2", "stroke-dasharray": "5,2" }, svg);
    st.flowArrow = el("line", { x1: String(a[0]), y1: String(a[1]), x2: String(a[0] + 46), y2: String(a[1]), stroke: "#5eead4", "stroke-width": "2.6", "marker-end": "url(#subFlowArr)" }, svg);
    st.flowX = [a[0], a[0] + 46];
    var n = P(0.53, 0.56), pt = P(1.0, 0.6), ph = P(0.03, 1.62), lu = P(-0.22, 2.0), di = P(-0.2, 2.5);
    var c = addCallouts(svg, [
      { x1: n[0], y1: n[1], x2: 208, y2: 24, text: "Nose clip", anchor: "start", tone: "air" },
      { x1: pt[0], y1: pt[1], x2: 238, y2: 42, text: "Pneumotach", anchor: "start", tone: "air" },
      { x1: 300, y1: 196, x2: 292, y2: 226, text: "Sidestream CO\u2082", anchor: "end", tone: "co2" },
      { x1: ph[0], y1: ph[1], x2: 74, y2: 118, text: "Phrenic nerve", anchor: "end", tone: "drive" },
      { x1: lu[0], y1: lu[1], x2: 74, y2: 156, text: "Lung", anchor: "end", tone: "air" },
      { x1: di[0], y1: di[1], x2: 74, y2: 196, text: "Diaphragm", anchor: "end", tone: "drive" }
    ]);
    st.labelsG = c.g;
    return finish(st);
  }

  function buildSleep(svg) {
    var st = profileScene(svg, "0 0 460 330", 76, 40, 196, true, "sleep"), P = st.P;
    el("rect", { x: "0", y: "266", width: "460", height: "14", rx: "3", fill: "#10233a", stroke: "#36577a", "stroke-width": "1" }, svg);
    el("rect", { x: "-8", y: "226", width: "476", height: "42", rx: "9", fill: "#182f49", stroke: "#4b6c8f", "stroke-width": "1.3" }, svg);
    el("rect", { x: "14", y: "206", width: "126", height: "26", rx: "13", fill: "#223f5f", stroke: "#6084a8", "stroke-width": "1.2" }, svg);
    var fig = profileBody(st, svg, false);
    B.glassLimb(fig, B.limb(B.ARM_SIDE.sk, B.ARM_SIDE.w));
    el("path", { d: "M286,227 C288,192 302,160 334,156 L470,154 L470,227 Z", fill: "#27496b", "fill-opacity": "0.82", stroke: "#4f7aa3", "stroke-width": "1.2" }, svg);
    el("path", { d: "M318,172 C360,166 420,166 470,166", fill: "none", stroke: "#7fa6cc", "stroke-width": "1", "stroke-opacity": "0.45" }, svg);
    var sen = el("g", {}, fig);
    el("path", { d: sm([[0.47, 0.63], [0.3, 0.66], [0.1, 0.6], [-0.05, 0.52], [-0.13, 0.57], [-0.2, 0.72], [-0.38, 0.8]], false), fill: "none", stroke: "#a8efe7", "stroke-width": "2", "stroke-linecap": "round" }, sen);
    el("rect", { x: "0.44", y: "0.6", width: "0.07", height: "0.04", rx: "0.01", fill: tc("air"), stroke: "#fff", "stroke-width": "0.8" }, sen);
    el("path", { d: sm([[0.48, 0.69], [0.4, 0.8], [0.3, 0.95], [0.1, 1.15]], false), fill: "none", stroke: "#5eead4", "stroke-width": "1.2" }, sen);
    el("rect", { x: "0.455", y: "0.655", width: "0.06", height: "0.04", rx: "0.01", fill: "#56b8ae", stroke: "#fff", "stroke-width": "0.8" }, sen);
    var ripChest = band(fig, 1.84, -0.42, 0.56, "#2b5d8a", tc("belt")), ripAbd = band(fig, 2.86, -0.36, 0.52, "#2b5d8a", tc("belt"));
    st.rips = [
      { el: ripChest, fn: function (rc) { return sc(-0.42, 0, 1 + 0.06 * rc / 0.89, 1); } },
      { el: ripAbd, fn: function (rc, ab) { return sc(-0.36, 0, 1 + 0.09 * ab / 0.8, 1); } }
    ];
    var nc = P(0.47, 0.62), th = P(0.5, 0.68), rt = P(0.52, 1.92), ra = P(0.5, 2.94), ow = P(0.035, 0.82), ph = P(0.0, 1.4), di = P(0.08, 2.3);
    var c = addCallouts(svg, [
      { x1: nc[0], y1: nc[1], x2: 20, y2: 84, text: "Nasal cannula", anchor: "start", tone: "air" },
      { x1: th[0], y1: th[1], x2: 96, y2: 112, text: "Thermistor", anchor: "start", tone: "air" },
      { x1: rt[0], y1: rt[1], x2: 188, y2: 76, text: "Thorax RIP", anchor: "start", tone: "belt" },
      { x1: ra[0], y1: ra[1], x2: 270, y2: 104, text: "Abdomen RIP", anchor: "start", tone: "belt" },
      { x1: ow[0], y1: ow[1], x2: 30, y2: 300, text: "Upper airway", anchor: "start", tone: "air" },
      { x1: ph[0], y1: ph[1], x2: 130, y2: 318, text: "Phrenic nerve", anchor: "start", tone: "drive" },
      { x1: di[0], y1: di[1], x2: 232, y2: 300, text: "Diaphragm", anchor: "start", tone: "drive" }
    ]);
    st.labelsG = c.g;
    return finish(st);
  }

  function buildMri(svg) {
    var st = profileScene(svg, "0 0 460 350", 52, 38, 200, true, "mri"), P = st.P;
    el("rect", { x: "0", y: "122", width: "258", height: "130", fill: "#0c1f33", "fill-opacity": "0.6" }, svg);
    el("path", { d: "M0,40 L230,40 C248,40 258,52 258,68 L258,110 C258,118 252,122 244,122 L0,122 Z", fill: "url(#subHousing)", stroke: "#7ea2c4", "stroke-width": "1.4" }, svg);
    el("path", { d: "M0,252 L244,252 C252,252 258,256 258,264 L258,306 C258,322 248,330 230,330 L0,330 Z", fill: "url(#subHousing)", stroke: "#7ea2c4", "stroke-width": "1.4" }, svg);
    el("path", { d: "M0,110 L246,110 M0,264 L246,264", stroke: "#9ec0db", "stroke-width": "1", "stroke-opacity": "0.3" }, svg);
    el("path", { d: "M330,231 L430,231 L420,340 L340,340 Z", fill: "#1b3350", stroke: "#4b6c8f", "stroke-width": "1.1" }, svg);
    el("path", { d: "M0,340 L460,340", stroke: "#36577a", "stroke-width": "1.2" }, svg);
    el("line", { x1: "250", y1: "134", x2: "16", y2: "134", stroke: "#01cfba", "stroke-width": "1.6", "marker-end": "url(#subB0Arr)" }, svg);
    el("rect", { x: "12", y: "221", width: "446", height: "10", rx: "3", fill: "#34506f", stroke: "#6f93b6", "stroke-width": "1.1" }, svg);
    el("path", { d: "M176,222 C180,236 196,240 214,240 L456,240", fill: "none", stroke: "#94a3b8", "stroke-width": "3.4", "stroke-linecap": "round" }, svg);
    var fig = profileBody(st, svg, false, { brainOpacity: "0.42" });
    B.glassLimb(fig, B.limb(B.ARM_SIDE.sk, B.ARM_SIDE.w));
    var belt = el("g", {}, fig);
    st.beltRect = el("rect", { x: "-0.4", y: "2.55", width: "0.9", height: "0.2", rx: "0.03", fill: "#cbd5e1", "fill-opacity": "0.9", stroke: tc("belt"), "stroke-width": "1.6" }, belt);
    for (var x = -0.34; x <= 0.45; x += 0.08) el("line", { x1: String(x), y1: "2.565", x2: String(x), y2: "2.735", stroke: "#64748b", "stroke-width": "1.1" }, belt);
    st.rips = [{ el: belt, fn: function (rc, ab) { return sc(-0.4, 0, 1 + 0.07 * (rc + ab) / 1.8, 1); } }];
    var coil = el("g", {}, svg);
    el("rect", { x: "26", y: "150", width: "82", height: "71", rx: "18", fill: "#9fc3e2", "fill-opacity": "0.07", stroke: "#9fc3e2", "stroke-width": "1.3", "stroke-opacity": "0.65" }, coil);
    [40, 54, 68, 82, 96].forEach(function (cxr) { el("line", { x1: String(cxr), y1: "152", x2: String(cxr), y2: "219", stroke: "#9fc3e2", "stroke-width": "1", "stroke-opacity": "0.25" }, coil); });
    st.b0Group = el("g", {}, svg);
    [0, 10, 20].forEach(function (dy) {
      el("path", { d: "M137," + (166 - dy) + " Q98," + (120 - dy) + " 62," + (164 - dy * 0.6), fill: "none", stroke: "#01cfba", "stroke-width": "1.6", "stroke-dasharray": "5,3", "marker-end": "url(#subB0Arr)" }, st.b0Group);
    });
    var bt = P(0.47, 2.65);
    var c = addCallouts(svg, [
      { x1: 236, y1: 64, x2: 272, y2: 26, text: "Magnet (cut away)", anchor: "start" },
      { x1: 240, y1: 134, x2: 272, y2: 60, text: "B\u2080 along the bore", anchor: "start", tone: "air" },
      { x1: 124, y1: 136, x2: 272, y2: 94, text: "Chest-to-head \u0394B\u2080", anchor: "start", tone: "air" },
      { x1: bt[0], y1: bt[1], x2: 272, y2: 132, text: "Pneumatic belt", anchor: "start", tone: "belt" },
      { x1: 30, y1: 156, x2: 8, y2: 22, text: "Head coil \u00b7 BOLD", anchor: "start", tone: "co2" }
    ]);
    st.labelsG = c.g;
    return finish(st);
  }

  var BUILD = {
    lab: function (svg) { return buildFront(svg, "lab"); },
    bedside: function (svg) { return buildFront(svg, "bedside"); },
    wearables: function (svg) { return buildFront(svg, "wearables"); },
    pulmonary: buildPulmonary, sleep: buildSleep, mri: buildMri
  };

  function activeFlags(keys) {
    var has = {}; (keys || []).forEach(function (k) { has[k] = true; });
    return {
      flow: !!has.flow, nasal: !!has.pressure, therm: !!has.therm, capno: !!has.capno,
      bands: !!(has.bands || has.bandsum), belt: !!has.belt, ecg: !!(has.ecg || has.bp), imped: !!has.imped,
      ppg: !!(has.ppg || has.spo2), mri: !!(has.mri || has.bold), meg: !!(has.megAp || has.megPitch), effort: !!has.effort
    };
  }

  function draw(svg, f, opts) {
    var o = opts || {}, scene = BUILD[o.scene] ? o.scene : "lab";
    if (!svg._sub || svg._sub.scene !== scene) svg._sub = BUILD[scene](svg);
    var st = svg._sub;
    st.labelsG.style.display = o.showLabels !== false ? "" : "none";
    if (st.groups) {
      var flags = activeFlags(scene === "bedside" ? ["capno", "imped", "ecg", "ppg"] : scene === "wearables" ? ["ppg"] : o.sensors);
      Object.keys(st.groups).forEach(function (k) { st.groups[k].forEach(function (g) { g.style.display = flags[k] ? "" : "none"; }); });
      Object.keys(st.labelEls).forEach(function (k) { st.labelEls[k].style.display = flags[k] ? "" : "none"; });
    }
    st.organs.setAttribute("opacity", o.revealHidden ? "1" : "0.62");
    if (!f) return;
    var vf = clamp(f.vFast || 0, 0, 1.2), vs = clamp(f.vSlow || 0, 0, 1.2), v = { vFast: vf, vSlow: vs, vMean: 0.5 * (vf + vs) };
    var rc = clamp(f.rc || 0, -0.35, 0.9), ab = clamp(f.ab || 0, -0.25, 0.95);
    var drive = clamp((f.pmus || 0) / Math.max(4, f.pmusPeak || 8), 0, 1.3), fl = f.beatFlash || 0;
    var t = isFinite(f.t) ? f.t : performance.now() / 1000;
    var key = rc.toFixed(3) + "," + ab.toFixed(3);
    if (key !== st.bodyKey) { st.body.set(st.outline(rc, ab)); st.bodyKey = key; }
    st.lungs.forEach(function (L) { L.el.setAttribute("transform", sc(L.ax, L.ay, 1 + st.lungScale[0] * v[L.k], 1 + st.lungScale[1] * v[L.k])); });
    st.heart.setAttribute("transform", sc(st.heartC[0], st.heartC[1], 1 + 0.07 * fl, 1 + 0.07 * fl));
    st.diaph.setAttribute("transform", "translate(" + (st.diaphV[0] * ab).toFixed(4) + "," + (st.diaphV[1] * ab).toFixed(4) + ")");
    var nOp = (0.3 + 0.7 * Math.min(1, drive)).toFixed(2);
    st.nerves.forEach(function (n) { n.setAttribute("opacity", nOp); });
    st.pulses.forEach(function (p) {
      if (drive < 0.12) { p.dot.setAttribute("opacity", "0"); return; }
      var len = p.nerve._len || (p.nerve._len = p.nerve.getTotalLength()), u = (t * 1.1 + p.k * 0.5) % 1, pt = p.nerve.getPointAtLength(u * len);
      p.dot.setAttribute("cx", pt.x.toFixed(4)); p.dot.setAttribute("cy", pt.y.toFixed(4));
      p.dot.setAttribute("opacity", (Math.min(1, drive) * (1 - 0.5 * u)).toFixed(2));
    });
    if (st.oro) { st.oro.setAttribute("stroke", f.closed ? "#f06438" : "#7dd3fc"); st.oro.setAttribute("stroke-width", f.closed ? "2" : "4"); }
    if (st.rips) st.rips.forEach(function (r) { r.el.setAttribute("transform", r.fn(rc, ab)); });
    if (st.beltRect) { st.beltRect.setAttribute("stroke", f.clipped ? tc("alt") : tc("belt")); st.beltRect.setAttribute("stroke-width", f.clipped ? "2.8" : "1.6"); }
    if (st.ppgLed) st.ppgLed.setAttribute("opacity", (0.4 + 0.6 * fl).toFixed(2));
    if (st.watchLed) st.watchLed.setAttribute("opacity", (0.35 + 0.65 * fl).toFixed(2));
    if (st.b0Group) st.b0Group.setAttribute("transform", "translate(0," + (-7 * clamp(f.vol || 0, 0, 1.2)).toFixed(2) + ")");
    if (st.flowArrow) {
      var q = f.flow || 0, inward = q > 0;
      st.flowArrow.setAttribute("x1", String(inward ? st.flowX[1] : st.flowX[0]));
      st.flowArrow.setAttribute("x2", String(inward ? st.flowX[0] : st.flowX[1]));
      st.flowArrow.setAttribute("opacity", Math.abs(q) > 0.03 ? "0.95" : "0.15");
    }
  }

  root.PhrenicSubject2D = { draw: draw };
})(window);

