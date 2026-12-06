/*
 * Neutral, inclusive translucent 2D Subject views with live internal physiology.
 * - scene === 'lab': upright front-facing modular mannequin where any of the 15
 *   sensors snap on/off from the Lab checkboxes.
 * - scene === 'pulmonary' | 'sleep' | 'mri' | 'bedside' | 'wearables':
 *   five contextual Explore scenes (seated PFT, supine PSG, supine MRI bore,
 *   clinical bedside, seated wearables) in the same neutral translucent style.
 */
(function (root) {
  "use strict";
  var NS = "http://www.w3.org/2000/svg";
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function el(tag, attrs, parent) {
    var n = document.createElementNS(NS, tag);
    for (var k in attrs) n.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(n);
    return n;
  }
  function addDefs(svg) {
    var defs = el("defs", {}, svg);
    var gBody = el("linearGradient", { id: "subBody", x1: "0", y1: "0", x2: "1", y2: "1" }, defs);
    el("stop", { offset: "0%", "stop-color": "#8cc2e6", "stop-opacity": "0.26" }, gBody);
    el("stop", { offset: "55%", "stop-color": "#3a6385", "stop-opacity": "0.14" }, gBody);
    el("stop", { offset: "100%", "stop-color": "#96cbe9", "stop-opacity": "0.24" }, gBody);
    var gBore = el("radialGradient", { id: "subBore", cx: "50%", cy: "50%", r: "50%" }, defs);
    el("stop", { offset: "72%", "stop-color": "#1b3552", "stop-opacity": "0" }, gBore);
    el("stop", { offset: "88%", "stop-color": "#6089ad", "stop-opacity": "0.35" }, gBore);
    el("stop", { offset: "96%", "stop-color": "#d8e7f4", "stop-opacity": "0.68" }, gBore);
    el("stop", { offset: "100%", "stop-color": "#23405f", "stop-opacity": "0.2" }, gBore);
    var mk = el("marker", { id: "subB0Arr", viewBox: "0 0 8 8", refX: "6", refY: "4", markerWidth: "5", markerHeight: "5", orient: "auto" }, defs);
    el("path", { d: "M0,1 L7,4 L0,7 Z", fill: "#01cfba" }, mk);
    var mkF = el("marker", { id: "subFlowArr", viewBox: "0 0 8 8", refX: "6", refY: "4", markerWidth: "5", markerHeight: "5", orient: "auto" }, defs);
    el("path", { d: "M0,1 L7,4 L0,7 Z", fill: "#5eead4" }, mkF);
    return defs;
  }
  function addCallouts(svg, specs) {
    var g = el("g", { class: "sub-labels" }, svg), map = {};
    specs.forEach(function (sp) {
      var item = el("g", {}, g);
      el("line", { x1: String(sp.x1), y1: String(sp.y1), x2: String(sp.x2), y2: String(sp.y2), stroke: "#cbd5e1", "stroke-width": "1", "stroke-opacity": "0.75" }, item);
      el("circle", { cx: String(sp.x1), cy: String(sp.y1), r: "2.3", fill: "#fff" }, item);
      var tx = el("text", { x: String(sp.x2 + (sp.anchor === "start" ? 4 : -4)), y: String(sp.y2 + 3.5), "text-anchor": sp.anchor, fill: "#e6edf5", "font-size": "11", "font-family": "IBM Plex Sans, system-ui, sans-serif", "font-weight": "500" }, item);
      tx.textContent = sp.text;
      if (sp.key) map[sp.key] = item;
    });
    return { g: g, map: map };
  }

  // ------------------------------------------------------------------
  // 1. Modular upright Lab silhouette (all 15 sensors snap on/off)
  // ------------------------------------------------------------------
  function buildLab(svg) {
    svg.setAttribute("viewBox", "0 0 360 440");
    svg.innerHTML = ""; addDefs(svg);
    var envMri = el("g", {}, svg);
    el("circle", { cx: "180", cy: "192", r: "166", fill: "url(#subBore)", stroke: "#9ec0db", "stroke-width": "2", "stroke-opacity": "0.55" }, envMri);
    el("circle", { cx: "180", cy: "192", r: "146", fill: "none", stroke: "#cde3f4", "stroke-width": "1.2", "stroke-opacity": "0.4" }, envMri);
    var b0Group = el("g", { opacity: "0.85" }, envMri);
    [146, 168, 192, 214].forEach(function (x) { el("line", { x1: String(x), y1: "175", x2: String(x), y2: "44", stroke: "#01cfba", "stroke-width": "1.6", "stroke-dasharray": "4,3", "marker-end": "url(#subB0Arr)" }, b0Group); });
    var envMeg = el("g", {}, svg);
    el("path", { d: "M116,112 C116,32 244,32 244,112 L236,128 L124,128 Z", fill: "#dce7f1", "fill-opacity": "0.22", stroke: "#a8c4dc", "stroke-width": "1.8" }, envMeg);
    el("rect", { x: "152", y: "12", width: "56", height: "30", rx: "6", fill: "#dce7f1", "fill-opacity": "0.25", stroke: "#a8c4dc", "stroke-width": "1.4" }, envMeg);

    el("path", { d: "M180,46 C155,46 142,66 144,94 C146,114 156,128 164,132 L164,148 C134,154 102,164 90,186 C80,204 76,256 76,314 C76,342 78,366 84,386 C88,396 102,396 106,382 C110,364 110,320 112,262 L118,262 L118,412 L242,412 L242,262 L248,262 C250,320 250,364 254,382 C258,396 272,396 276,386 C282,366 284,342 284,314 C284,256 280,204 270,186 C258,164 226,154 196,148 L196,132 C204,128 214,114 216,94 C218,66 205,46 180,46 Z", fill: "url(#subBody)", stroke: "#9bc4e2", "stroke-width": "1.6", "stroke-opacity": "0.78" }, svg);
    el("path", { d: "M136,164 Q158,172 180,168 Q202,172 224,164", fill: "none", stroke: "#9bc4e2", "stroke-width": "1", "stroke-opacity": "0.35" }, svg);

    var organs = el("g", {}, svg);
    el("path", { d: "M176,126 L176,184 M184,126 L184,184", stroke: "#9bc4e2", "stroke-width": "1.5", "stroke-opacity": "0.55" }, organs);
    el("path", { d: "M180,182 L154,204 M180,182 L206,204", stroke: "#7fb3d5", "stroke-width": "2.5", "stroke-opacity": "0.45", "stroke-linecap": "round" }, organs);
    var lungR = el("path", { d: "M173,174 C146,174 128,200 126,244 C126,262 142,268 171,260 Z", fill: "#e39aa5", "fill-opacity": "0.34", stroke: "#f0b8c0", "stroke-width": "1.2" }, organs);
    var lungL = el("path", { d: "M187,174 C214,174 232,200 234,244 C234,262 218,268 189,260 Z", fill: "#e39aa5", "fill-opacity": "0.34", stroke: "#f0b8c0", "stroke-width": "1.2" }, organs);
    var heart = el("path", { d: "M186,206 C176,198 166,210 171,226 C175,240 188,248 197,246 C206,242 208,224 202,212 C198,204 191,202 186,206 Z", fill: "#d94b45", "fill-opacity": "0.64", stroke: "#f0807a", "stroke-width": "1.1" }, organs);
    var diaph = el("path", { d: "M122,272 Q180,250 238,272", fill: "none", stroke: "#f5c542", "stroke-width": "3.4", "stroke-linecap": "round" }, organs);
    var phrenic = el("path", { d: "M167,132 C164,172 152,216 146,263 M193,132 C196,172 208,216 214,263", fill: "none", stroke: "#f5c542", "stroke-width": "1.5", "stroke-dasharray": "3,2" }, organs);

    var sFlow = el("g", {}, svg);
    el("path", { d: "M174,88 C174,82 186,82 186,88 L184,96 L176,96 Z", fill: "#7dd3fc", stroke: "#e0f2fe", "stroke-width": "1.1" }, sFlow);
    el("rect", { x: "172", y: "103", width: "16", height: "11", rx: "3", fill: "#f1f5f9", stroke: "#01cfba", "stroke-width": "1.3" }, sFlow);
    el("path", { d: "M188,108 L224,108 C232,108 236,114 236,122 L236,158", fill: "none", stroke: "#e2e8f0", "stroke-width": "5", "stroke-linecap": "round" }, sFlow);
    el("rect", { x: "202", y: "101", width: "18", height: "14", rx: "3", fill: "#ffffff", stroke: "#007a70", "stroke-width": "1.4" }, sFlow);
    var sNasal = el("g", {}, svg);
    el("path", { d: "M145,92 C148,102 166,102 175,98 L185,98 C194,102 212,102 215,92", fill: "none", stroke: "#e0f2fe", "stroke-width": "2.2", "stroke-linecap": "round" }, sNasal);
    el("rect", { x: "174", y: "94", width: "12", height: "5", rx: "2", fill: "#38bdf8", stroke: "#fff", "stroke-width": "0.8" }, sNasal);
    var sTherm = el("g", {}, svg);
    el("rect", { x: "175", y: "102", width: "10", height: "7", rx: "2", fill: "#14b8a6", stroke: "#fff", "stroke-width": "0.9" }, sTherm);
    el("path", { d: "M180,109 L180,140 C180,152 194,158 202,168", fill: "none", stroke: "#5eead4", "stroke-width": "1.3" }, sTherm);
    var sCapno = el("g", {}, svg);
    el("path", { d: "M183,99 C202,102 214,106 218,120 L226,174", fill: "none", stroke: "#f5d142", "stroke-width": "1.8", "stroke-dasharray": "5,2" }, sCapno);
    el("circle", { cx: "183", cy: "99", r: "3.2", fill: "#f5d142", stroke: "#0b1e33", "stroke-width": "0.8" }, sCapno);
    var sBands = el("g", {}, svg), ripChest = el("g", {}, sBands), ripAbd = el("g", {}, sBands);
    el("rect", { x: "116", y: "222", width: "128", height: "14", rx: "3", fill: "#1d4ed8", "fill-opacity": "0.84", stroke: "#93c5fd", "stroke-width": "1.2" }, ripChest);
    el("rect", { x: "170", y: "220", width: "20", height: "18", rx: "3", fill: "#1e293b", stroke: "#93c5fd", "stroke-width": "1.1" }, ripChest);
    el("rect", { x: "118", y: "294", width: "124", height: "14", rx: "3", fill: "#0284c7", "fill-opacity": "0.84", stroke: "#bae6fd", "stroke-width": "1.2" }, ripAbd);
    el("rect", { x: "170", y: "292", width: "20", height: "18", rx: "3", fill: "#1e293b", stroke: "#bae6fd", "stroke-width": "1.1" }, ripAbd);
    var sBelt = el("g", {}, svg);
    var beltRect = el("rect", { x: "116", y: "274", width: "128", height: "16", rx: "5", fill: "#cbd5e1", "fill-opacity": "0.88", stroke: "#38bdf8", "stroke-width": "1.5" }, sBelt);
    for (var bx = 126; bx <= 234; bx += 9) el("line", { x1: String(bx), y1: "275", x2: String(bx), y2: "289", stroke: "#64748b", "stroke-width": "1.2" }, sBelt);
    el("rect", { x: "170", y: "271", width: "20", height: "22", rx: "3", fill: "#334155", stroke: "#38bdf8", "stroke-width": "1.2" }, sBelt);
    el("path", { d: "M244,282 C264,282 272,296 272,320 L272,380", fill: "none", stroke: "#94a3b8", "stroke-width": "3.4", "stroke-linecap": "round" }, sBelt);
    var sEcg = el("g", {}, svg);
    [[142, 186, "#ef4444"], [218, 186, "#facc15"], [186, 246, "#22c55e"]].forEach(function (pt) {
      el("path", { d: "M" + pt[0] + "," + pt[1] + " Q180,290 180,350", fill: "none", stroke: "#cbd5e1", "stroke-width": "1.1", opacity: "0.7" }, sEcg);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "7.5", fill: "#f8fafc", stroke: "#94a3b8", "stroke-width": "1" }, sEcg);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "3.2", fill: pt[2] }, sEcg);
    });
    var sImp = el("g", {}, svg);
    [[122, 242], [238, 242]].forEach(function (pt) {
      el("rect", { x: String(pt[0] - 6), y: String(pt[1] - 12), width: "12", height: "24", rx: "4", fill: "#e2e8f0", stroke: "#64748b", "stroke-width": "1.1" }, sImp);
      el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "2.5", fill: "#0284c7" }, sImp);
    });
    var sPpg = el("g", {}, svg);
    el("rect", { x: "256", y: "368", width: "18", height: "28", rx: "6", fill: "#f8fafc", stroke: "#1e3a5f", "stroke-width": "1.5" }, sPpg);
    var ppgLed = el("circle", { cx: "265", cy: "382", r: "4.2", fill: "#ff3b30" }, sPpg);
    var sMegCoils = el("g", {}, svg);
    [[180, 74], [148, 86], [212, 86]].forEach(function (pt) { el("circle", { cx: String(pt[0]), cy: String(pt[1]), r: "3.5", fill: "#38bdf8", stroke: "#fff", "stroke-width": "1" }, sMegCoils); });

    var c = addCallouts(svg, [
      { key: "flow", x1: 212, y1: 108, x2: 250, y2: 86, text: "Spirometer", anchor: "start" },
      { key: "nasal", x1: 214, y1: 95, x2: 250, y2: 68, text: "Nasal cannula", anchor: "start" },
      { key: "therm", x1: 184, y1: 105, x2: 250, y2: 112, text: "Thermistor", anchor: "start" },
      { key: "capno", x1: 218, y1: 120, x2: 250, y2: 132, text: "CO\u2082 line", anchor: "start" },
      { key: "ecg", x1: 224, y1: 186, x2: 256, y2: 174, text: "3-lead ECG", anchor: "start" },
      { key: "bands", x1: 116, y1: 228, x2: 70, y2: 216, text: "RIP bands", anchor: "end" },
      { key: "belt", x1: 116, y1: 282, x2: 70, y2: 282, text: "MRI belt", anchor: "end" },
      { key: "imped", x1: 116, y1: 242, x2: 70, y2: 248, text: "Impedance", anchor: "end" },
      { key: "ppg", x1: 274, y1: 382, x2: 292, y2: 374, text: "PPG", anchor: "start" },
      { key: "mri", x1: 246, y1: 58, x2: 278, y2: 42, text: "MRI bore / B\u2080", anchor: "start" },
      { key: "meg", x1: 240, y1: 66, x2: 272, y2: 52, text: "MEG dewar", anchor: "start" },
      { key: "effort", x1: 158, y1: 180, x2: 74, y2: 162, text: "Phrenic drive", anchor: "end" }
    ]);
    return {
      scene: "lab", organs: organs, lungR: lungR, lungL: lungL, heart: heart, diaph: diaph, phrenic: phrenic,
      ripChest: ripChest, ripAbd: ripAbd, beltRect: beltRect, ppgLed: ppgLed, b0Group: b0Group,
      labelsG: c.g, labelEls: c.map,
      groups: { flow: [sFlow], nasal: [sNasal], therm: [sTherm], capno: [sCapno], bands: [sBands],
        belt: [sBelt], ecg: [sEcg], imped: [sImp], ppg: [sPpg], mri: [envMri], meg: [envMeg, sMegCoils] }
    };
  }

  // ------------------------------------------------------------------
  // 2. Contextual Explore Scene: MRI scanner (supine inside bore cross-section)
  // ------------------------------------------------------------------
  function buildMri(svg) {
    svg.setAttribute("viewBox", "0 0 420 400");
    svg.innerHTML = ""; addDefs(svg);
    // MRI gantry bore rings + scanner table
    el("circle", { cx: "210", cy: "195", r: "168", fill: "url(#subBore)", stroke: "#9ec0db", "stroke-width": "2.2", "stroke-opacity": "0.65" }, svg);
    el("circle", { cx: "210", cy: "195", r: "142", fill: "#0c1e32", stroke: "#d0e4f5", "stroke-width": "1.6", "stroke-opacity": "0.55" }, svg);
    el("rect", { x: "58", y: "268", width: "304", height: "14", rx: "4", fill: "#334e6b", stroke: "#7ea2c4", "stroke-width": "1.2" }, svg);
    el("rect", { x: "76", y: "258", width: "268", height: "10", rx: "3", fill: "#1d354f", stroke: "#587a9c", "stroke-width": "1" }, svg);
    // Supine neutral translucent human profile (head left, chest/abdomen centre-right)
    el("path", { d: "M102,226 C88,226 80,214 82,196 C84,180 96,170 112,170 C128,170 138,182 140,196 L154,198 C166,184 202,176 244,182 C278,186 310,194 342,202 L342,256 L112,256 C104,256 100,248 102,238 Z", fill: "url(#subBody)", stroke: "#9bc4e2", "stroke-width": "1.6", "stroke-opacity": "0.82" }, svg);
    // Translucent internal brain, lung, heart, diaphragm (supine)
    var organs = el("g", {}, svg);
    el("ellipse", { cx: "108", cy: "192", rx: "18", ry: "14", fill: "#b49ae6", "fill-opacity": "0.35", stroke: "#d2c0f5", "stroke-width": "1" }, organs);
    var lungR = el("path", { d: "M174,194 C194,186 226,188 238,206 C244,224 234,244 210,246 C186,246 170,232 170,212 Z", fill: "#e39aa5", "fill-opacity": "0.38", stroke: "#f0b8c0", "stroke-width": "1.2" }, organs);
    var heart = el("ellipse", { cx: "206", cy: "228", rx: "14", ry: "10", fill: "#d94b45", "fill-opacity": "0.65", stroke: "#f0807a", "stroke-width": "1" }, organs);
    var diaph = el("path", { d: "M244,188 Q232,218 244,250", fill: "none", stroke: "#f5c542", "stroke-width": "3.4", "stroke-linecap": "round" }, organs);
    // Corrugated pneumatic belt around lower ribs/abdomen + tubing exiting bore
    var beltRect = el("rect", { x: "242", y: "178", width: "20", height: "80", rx: "5", fill: "#cbd5e1", "fill-opacity": "0.9", stroke: "#38bdf8", "stroke-width": "1.8" }, svg);
    for (var by = 186; by <= 250; by += 8) el("line", { x1: "243", y1: String(by), x2: "261", y2: String(by), stroke: "#64748b", "stroke-width": "1.2" }, svg);
    el("path", { d: "M252,258 L252,298 C252,316 266,326 286,326 L362,326", fill: "none", stroke: "#94a3b8", "stroke-width": "3.8", "stroke-linecap": "round" }, svg);
    // Chest-to-head B0 field shift lines arching from lungs to brain
    var b0Group = el("g", {}, svg);
    [0, 14, 28].forEach(function (dy) {
      el("path", { d: "M220," + (176 - dy) + " Q165," + (120 - dy) + " 114," + (162 - dy * 0.5), fill: "none", stroke: "#01cfba", "stroke-width": "1.7", "stroke-dasharray": "5,3", "marker-end": "url(#subB0Arr)" }, b0Group);
    });
    var c = addCallouts(svg, [
      { x1: 88, y1: 86, x2: 46, y2: 56, text: "MRI bore", anchor: "start" },
      { x1: 170, y1: 122, x2: 244, y2: 88, text: "Chest-to-head B\u2080 shift", anchor: "start" },
      { x1: 256, y1: 226, x2: 286, y2: 312, text: "Pneumatic belt", anchor: "start" },
      { x1: 108, y1: 192, x2: 14, y2: 148, text: "BOLD / head", anchor: "start" }
    ]);
    return { scene: "mri", organs: organs, lungR: lungR, lungL: null, heart: heart, diaph: diaph, beltRect: beltRect, b0Group: b0Group, labelsG: c.g };
  }

  // ------------------------------------------------------------------
  // 3. Contextual Explore Scene: Sleep lab PSG (supine on pillow + RIP + cannula)
  // ------------------------------------------------------------------
  function buildSleep(svg) {
    svg.setAttribute("viewBox", "0 0 420 400");
    svg.innerHTML = ""; addDefs(svg);
    // Mattress & pillow
    el("rect", { x: "32", y: "268", width: "356", height: "36", rx: "8", fill: "#182f49", stroke: "#4b6c8f", "stroke-width": "1.3" }, svg);
    el("rect", { x: "48", y: "230", width: "94", height: "38", rx: "14", fill: "#223f5f", stroke: "#6084a8", "stroke-width": "1.2" }, svg);
    // Supine neutral translucent silhouette
    el("path", { d: "M96,226 C82,226 74,212 76,194 C78,176 92,166 108,166 C124,166 136,178 138,194 L154,196 C168,180 206,174 252,180 C288,184 328,194 366,204 L366,266 L108,266 C98,266 94,256 96,242 Z", fill: "url(#subBody)", stroke: "#9bc4e2", "stroke-width": "1.6", "stroke-opacity": "0.82" }, svg);
    var organs = el("g", {}, svg);
    var airway = el("path", { d: "M116,206 Q142,208 168,210", fill: "none", stroke: "#7dd3fc", "stroke-width": "4", "stroke-linecap": "round" }, organs);
    var lungR = el("path", { d: "M174,192 C196,184 228,186 240,206 C246,226 236,246 210,248 C186,248 168,232 168,212 Z", fill: "#e39aa5", "fill-opacity": "0.38", stroke: "#f0b8c0", "stroke-width": "1.2" }, organs);
    var diaph = el("path", { d: "M246,186 Q234,218 246,254", fill: "none", stroke: "#f5c542", "stroke-width": "3.4", "stroke-linecap": "round" }, organs);
    // Nasal cannula + thermistor
    el("path", { d: "M84,186 C86,174 102,172 110,178", fill: "none", stroke: "#e0f2fe", "stroke-width": "2.4", "stroke-linecap": "round" }, svg);
    el("circle", { cx: "84", cy: "186", r: "3.5", fill: "#38bdf8", stroke: "#fff", "stroke-width": "0.9" }, svg);
    el("rect", { x: "78", y: "195", width: "9", height: "6", rx: "2", fill: "#14b8a6", stroke: "#fff", "stroke-width": "0.8" }, svg);
    // Thorax & Abdomen RIP bands (animate independently—showing paradox on OSA!)
    var ripChest = el("g", {}, svg);
    el("rect", { x: "196", y: "175", width: "18", height: "90", rx: "4", fill: "#1d4ed8", "fill-opacity": "0.85", stroke: "#93c5fd", "stroke-width": "1.4" }, ripChest);
    el("rect", { x: "194", y: "210", width: "22", height: "18", rx: "3", fill: "#0f172a", stroke: "#93c5fd", "stroke-width": "1.1" }, ripChest);
    var ripAbd = el("g", {}, svg);
    el("rect", { x: "262", y: "180", width: "18", height: "85", rx: "4", fill: "#0284c7", "fill-opacity": "0.85", stroke: "#bae6fd", "stroke-width": "1.4" }, ripAbd);
    el("rect", { x: "260", y: "214", width: "22", height: "18", rx: "3", fill: "#0f172a", stroke: "#bae6fd", "stroke-width": "1.1" }, ripAbd);
    var c = addCallouts(svg, [
      { x1: 84, y1: 184, x2: 122, y2: 102, text: "Nasal cannula", anchor: "start" },
      { x1: 80, y1: 198, x2: 52, y2: 146, text: "Thermistor", anchor: "start" },
      { x1: 205, y1: 175, x2: 222, y2: 126, text: "Thorax RIP", anchor: "start" },
      { x1: 271, y1: 180, x2: 294, y2: 146, text: "Abdomen RIP", anchor: "start" }
    ]);
    return { scene: "sleep", organs: organs, airway: airway, lungR: lungR, diaph: diaph, ripChest: ripChest, ripAbd: ripAbd, labelsG: c.g };
  }

  // ------------------------------------------------------------------
  // 4. Contextual Explore Scene: Pulmonary / Asthma (seated profile + pneumotach)
  // ------------------------------------------------------------------
  function buildPulmonary(svg) {
    svg.setAttribute("viewBox", "0 0 380 420");
    svg.innerHTML = ""; addDefs(svg);
    // Chair back & seated neutral translucent profile facing right
    el("rect", { x: "56", y: "170", width: "26", height: "200", rx: "10", fill: "#182f49", stroke: "#4b6c8f", "stroke-width": "1.2" }, svg);
    el("path", { d: "M150,58 C122,58 104,80 106,112 C108,136 118,150 128,158 L124,178 C98,188 86,214 86,256 L86,390 L220,390 L222,256 C224,218 210,192 184,180 L180,156 C192,150 202,138 206,120 L212,114 L206,104 C208,76 184,58 150,58 Z", fill: "url(#subBody)", stroke: "#9bc4e2", "stroke-width": "1.6", "stroke-opacity": "0.82" }, svg);
    var organs = el("g", {}, svg);
    el("path", { d: "M158,142 L158,214", stroke: "#9bc4e2", "stroke-width": "4", "stroke-opacity": "0.5" }, organs);
    var lungR = el("path", { d: "M152,200 C124,204 108,236 112,288 C116,310 144,314 186,304 C202,298 204,264 196,232 C190,210 172,198 152,200 Z", fill: "#e39aa5", "fill-opacity": "0.36", stroke: "#f0b8c0", "stroke-width": "1.3" }, organs);
    var diaph = el("path", { d: "M112,318 Q158,296 204,316", fill: "none", stroke: "#f5c542", "stroke-width": "3.4", "stroke-linecap": "round" }, organs);
    var phrenic = el("path", { d: "M146,154 C140,204 134,256 132,306", fill: "none", stroke: "#f5c542", "stroke-width": "1.6", "stroke-dasharray": "3,2" }, organs);
    // Nose clip + inline pneumotach spirometer mouthpiece + handle + sidestream CO2 line
    el("path", { d: "M205,98 C212,92 220,98 215,108 L207,108 Z", fill: "#7dd3fc", stroke: "#e0f2fe", "stroke-width": "1.1" }, svg);
    el("rect", { x: "202", y: "120", width: "52", height: "18", rx: "4", fill: "#f8fafc", stroke: "#01cfba", "stroke-width": "1.6" }, svg);
    el("rect", { x: "238", y: "116", width: "30", height: "26", rx: "5", fill: "#e2e8f0", stroke: "#007a70", "stroke-width": "1.5" }, svg);
    el("rect", { x: "245", y: "142", width: "16", height: "68", rx: "6", fill: "#f1f5f9", stroke: "#64748b", "stroke-width": "1.4" }, svg);
    el("path", { d: "M268,136 C288,140 296,162 296,196 L296,356", fill: "none", stroke: "#f5d142", "stroke-width": "2", "stroke-dasharray": "5,2" }, svg);
    var flowArrow = el("line", { x1: "274", y1: "129", x2: "316", y2: "129", stroke: "#5eead4", "stroke-width": "2.6", "marker-end": "url(#subFlowArr)" }, svg);
    var c = addCallouts(svg, [
      { x1: 215, y1: 100, x2: 248, y2: 74, text: "Nose clip", anchor: "start" },
      { x1: 254, y1: 116, x2: 268, y2: 100, text: "Pneumotach", anchor: "start" },
      { x1: 296, y1: 210, x2: 268, y2: 238, text: "Sidestream CO\u2082", anchor: "start" }
    ]);
    return { scene: "pulmonary", organs: organs, lungR: lungR, diaph: diaph, phrenic: phrenic, flowArrow: flowArrow, labelsG: c.g };
  }

  // ------------------------------------------------------------------
  // 5. Contextual Explore Scene: Bedside / Anaesthesia (supine bed + ECG + capno + imp + PPG)
  // ------------------------------------------------------------------
  function buildBedside(svg) {
    var st = buildLab(svg);
    st.scene = "bedside";
    // Add clinical pillow + blanket framing behind/below the silhouette
    var bg = el("g", {}, null);
    el("rect", { x: "108", y: "30", width: "144", height: "94", rx: "14", fill: "#1b3450", stroke: "#4d7094", "stroke-width": "1.2" }, bg);
    el("rect", { x: "62", y: "318", width: "236", height: "106", rx: "10", fill: "#182f49", "fill-opacity": "0.85", stroke: "#4d7094", "stroke-width": "1.2" }, bg);
    svg.insertBefore(bg, svg.firstChild);
    return st;
  }

  // ------------------------------------------------------------------
  // 6. Contextual Explore Scene: Wearables / Ageing (seated + chest strap + watch + finger PPG)
  // ------------------------------------------------------------------
  function buildWearables(svg) {
    var st = buildLab(svg);
    st.scene = "wearables";
    // Add wrist wearable band on the right-side forearm
    var watch = el("g", {}, svg);
    el("rect", { x: "246", y: "324", width: "36", height: "14", rx: "4", fill: "#1e293b", stroke: "#94a3b8", "stroke-width": "1.2" }, watch);
    el("rect", { x: "255", y: "319", width: "18", height: "24", rx: "4", fill: "#0f172a", stroke: "#01cfba", "stroke-width": "1.3" }, watch);
    // Add chest ECG strap overlay
    el("rect", { x: "116", y: "222", width: "128", height: "12", rx: "3", fill: "#1e293b", "fill-opacity": "0.88", stroke: "#94a3b8", "stroke-width": "1.1" }, watch);
    el("rect", { x: "166", y: "218", width: "28", height: "20", rx: "5", fill: "#334155", stroke: "#e85d56", "stroke-width": "1.3" }, watch);
    var wc = addCallouts(svg, [
      { x1: 116, y1: 228, x2: 72, y2: 214, text: "ECG strap", anchor: "end" },
      { x1: 274, y1: 331, x2: 292, y2: 324, text: "Watch", anchor: "start" }
    ]);
    st.wearLabels = wc.g;
    return st;
  }

  function activeFlags(keys) {
    var has = {}; (keys || []).forEach(function (k) { has[k] = true; });
    return {
      flow: !!has.flow, nasal: !!has.pressure, therm: !!has.therm, capno: !!has.capno,
      bands: !!(has.bands || has.bandsum), belt: !!has.belt, ecg: !!has.ecg, imped: !!has.imped,
      ppg: !!has.ppg, mri: !!(has.mri || has.bold), meg: !!(has.megAp || has.megPitch), effort: !!has.effort
    };
  }

  function draw(svg, f, opts) {
    var o = opts || {}, scene = o.scene || "lab";
    if (!svg._sub || svg._sub.scene !== scene) {
      if (scene === "mri") svg._sub = buildMri(svg);
      else if (scene === "sleep") svg._sub = buildSleep(svg);
      else if (scene === "pulmonary") svg._sub = buildPulmonary(svg);
      else if (scene === "bedside") svg._sub = buildBedside(svg);
      else if (scene === "wearables") svg._sub = buildWearables(svg);
      else svg._sub = buildLab(svg);
    }
    var st = svg._sub, showLabels = o.showLabels !== false;
    if (st.labelsG) st.labelsG.style.display = showLabels ? "" : "none";
    if (st.wearLabels) st.wearLabels.style.display = showLabels ? "" : "none";
    if (st.groups) {
      var flags = activeFlags(scene === "bedside" ? ["capno", "imped", "ecg", "ppg"] : scene === "wearables" ? ["ppg"] : o.sensors);
      Object.keys(st.groups).forEach(function (k) {
        var vis = flags[k] ? "" : "none";
        st.groups[k].forEach(function (g) { g.style.display = vis; });
      });
      if (st.labelEls) Object.keys(st.labelEls).forEach(function (k) { st.labelEls[k].style.display = flags[k] ? "" : "none"; });
    }
    if (!f) return;
    var vf = clamp(f.vFast || 0, 0, 1.2), vs = clamp(f.vSlow || 0, 0, 1.2);
    var rc = clamp(f.rc || 0, -0.35, 0.9), ab = clamp(f.ab || 0, -0.25, 0.95);
    var drive = clamp((f.pmus || 0) / Math.max(4, f.pmusPeak || 8), 0, 1.3), fl = f.beatFlash || 0;
    if (st.organs) st.organs.setAttribute("opacity", o.revealHidden ? "1.0" : "0.58");
    if (st.lungR && st.scene === "lab" || st.scene === "bedside" || st.scene === "wearables") {
      st.lungR.setAttribute("transform", "translate(150,220) scale(" + (1 + 0.08 * vf).toFixed(3) + "," + (1 + 0.05 * vf).toFixed(3) + ") translate(-150,-220)");
      if (st.lungL) st.lungL.setAttribute("transform", "translate(210,220) scale(" + (1 + 0.08 * vs).toFixed(3) + "," + (1 + 0.05 * vs).toFixed(3) + ") translate(-210,-220)");
    } else if (st.lungR) {
      st.lungR.setAttribute("transform", "translate(205,218) scale(" + (1 + 0.07 * vf).toFixed(3) + ") translate(-205,-218)");
    }
    if (st.heart) st.heart.setAttribute("transform", "translate(190,225) scale(" + (1 + 0.08 * fl).toFixed(3) + ") translate(-190,-225)");
    if (st.diaph) {
      if (st.scene === "mri" || st.scene === "sleep") st.diaph.setAttribute("transform", "translate(" + (10 * ab).toFixed(2) + ",0)");
      else st.diaph.setAttribute("transform", "translate(0," + (12 * ab).toFixed(2) + ")");
    }
    if (st.phrenic) st.phrenic.setAttribute("opacity", (0.3 + 0.7 * Math.min(1, drive)).toFixed(2));
    if (st.airway) st.airway.setAttribute("stroke", f.closed ? "#f06438" : "#7dd3fc");
    if (st.ripChest) {
      if (st.scene === "sleep") st.ripChest.setAttribute("transform", "translate(0," + (-8 * rc).toFixed(2) + ")");
      else st.ripChest.setAttribute("transform", "translate(180,229) scale(" + (1 + 0.045 * rc).toFixed(3) + ",1) translate(-180,-229)");
    }
    if (st.ripAbd) {
      if (st.scene === "sleep") st.ripAbd.setAttribute("transform", "translate(0," + (-9 * ab).toFixed(2) + ")");
      else st.ripAbd.setAttribute("transform", "translate(180,301) scale(" + (1 + 0.05 * ab).toFixed(3) + ",1) translate(-180,-301)");
    }
    if (st.beltRect) { st.beltRect.setAttribute("stroke", f.clipped ? "#f06438" : "#38bdf8"); st.beltRect.setAttribute("stroke-width", f.clipped ? "2.8" : "1.6"); }
    if (st.ppgLed) st.ppgLed.setAttribute("opacity", (0.4 + 0.6 * fl).toFixed(2));
    if (st.b0Group) st.b0Group.setAttribute("transform", "translate(0," + (-7 * clamp(f.vol || 0, 0, 1.2)).toFixed(2) + ")");
    if (st.flowArrow) st.flowArrow.setAttribute("opacity", Math.abs(f.flow || 0) > 0.03 ? "0.9" : "0.15");
  }

  root.PhrenicSubject2D = { draw: draw };
})(window);
