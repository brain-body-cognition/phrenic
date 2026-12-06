/*
 * Shared 2D anatomy for the Subject views: smooth contours, limbs, and the organ sets
 * for a front (coronal) figure in screen pixels and a profile (sagittal) figure drawn
 * in head units, which a scene places upright, seated or supine with one transform.
 * Lung lobes follow the schematic-figure lungs() outline (Shane Lindsay, own work).
 */
(function (root) {
  "use strict";
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent) {
    var n = document.createElementNS(NS, tag);
    for (var k in attrs) n.setAttribute(k, attrs[k]);
    if (attrs.stroke && attrs.stroke !== "none") n.setAttribute("vector-effect", "non-scaling-stroke");
    if (parent) parent.appendChild(n);
    return n;
  }
  function f3(v) { return String(Math.round(v * 1000) / 1000); }
  // Catmull-Rom spline through the points; a third element of 1 marks a sharp corner.
  function smooth(pts, closed, s) {
    var n = pts.length, k = (s === undefined ? 0.5 : s) / 3;
    function P(i) { return closed ? pts[(i + n) % n] : pts[Math.max(0, Math.min(n - 1, i))]; }
    var d = "M" + f3(pts[0][0]) + "," + f3(pts[0][1]), last = closed ? n : n - 1;
    for (var i = 0; i < last; i++) {
      var p0 = P(i - 1), p1 = P(i), p2 = P(i + 1), p3 = P(i + 2);
      var c1 = p1[2] ? p1 : [p1[0] + (p2[0] - p0[0]) * k, p1[1] + (p2[1] - p0[1]) * k];
      var c2 = p2[2] ? p2 : [p2[0] - (p3[0] - p1[0]) * k, p2[1] - (p3[1] - p1[1]) * k];
      d += "C" + f3(c1[0]) + "," + f3(c1[1]) + " " + f3(c2[0]) + "," + f3(c2[1]) + " " + f3(p2[0]) + "," + f3(p2[1]);
    }
    return closed ? d + "Z" : d;
  }
  // Closed outline around a jointed skeleton (shoulder, elbow, wrist, hand) with a half-width per joint.
  function limb(sk, w) {
    var L = [], R = [], n = sk.length;
    for (var i = 0; i < n; i++) {
      var a = sk[Math.max(0, i - 1)], b = sk[Math.min(n - 1, i + 1)];
      var dx = b[0] - a[0], dy = b[1] - a[1], m = Math.hypot(dx, dy) || 1;
      L.push([sk[i][0] - dy / m * w[i], sk[i][1] + dx / m * w[i]]);
      R.push([sk[i][0] + dy / m * w[i], sk[i][1] - dx / m * w[i]]);
    }
    var e = sk[n - 1], e0 = sk[n - 2], ux = e[0] - e0[0], uy = e[1] - e0[1], um = Math.hypot(ux, uy) || 1;
    var s0 = sk[0], s1 = sk[1], vx = s0[0] - s1[0], vy = s0[1] - s1[1], vm = Math.hypot(vx, vy) || 1;
    var tip = [e[0] + ux / um * w[n - 1] * 0.95, e[1] + uy / um * w[n - 1] * 0.95];
    var cap = [s0[0] + vx / vm * w[0] * 0.7, s0[1] + vy / vm * w[0] * 0.7];
    return smooth(L.concat([tip], R.reverse(), [cap]), true, 0.5);
  }
  function bump(y, c, h) { var u = (y - c) / h; return Math.abs(u) >= 1 ? 0 : 0.5 + 0.5 * Math.cos(Math.PI * u); }

  var C = {
    line: "#a9d3f0", rim: "#e6f4ff", bone: "#d3e5f5", lung: "#e39aa5", lungLine: "#f3bcc4",
    heart: "#d94b45", heartLine: "#f0807a", gold: "#f5c542", air: "#7dd3fc", brain: "#b49ae6"
  };

  // Glass body: gradient fill, outline and a soft inner rim, all sharing one live outline.
  function glassBody(g, id) {
    var cp = el("clipPath", { id: id }, g), clip = el("path", { d: "" }, cp);
    var fill = el("path", { d: "", fill: "url(#subBody)", stroke: C.line, "stroke-width": "1.5", "stroke-opacity": "0.85", "stroke-linejoin": "round" }, g);
    var rim = el("path", { d: "", fill: "none", stroke: C.rim, "stroke-width": "7", "stroke-opacity": "0.09", "clip-path": "url(#" + id + ")" }, g);
    return { set: function (d) { clip.setAttribute("d", d); fill.setAttribute("d", d); rim.setAttribute("d", d); }, fill: fill };
  }
  function glassLimb(g, d) {
    el("path", { d: d, fill: "url(#subBody)", stroke: C.line, "stroke-width": "1.3", "stroke-opacity": "0.9", "stroke-linejoin": "round" }, g);
  }

  // ------------------------------------------------------------------
  // Front (coronal) figure, screen pixels, midline x = 180, crown y = 36.
  // Points run from the crown down the right-hand side of the image; [dx, y, corner, region].
  // ------------------------------------------------------------------
  var FRONT_HALF = [
    [0, 36], [17, 38], [27, 46], [32, 60], [33, 73],
    [34, 79], [37.5, 83], [38, 93], [35, 100],
    [29, 108], [21, 119], [15.5, 127], [15, 139], [17, 147],
    [29, 153], [46, 158.5], [62, 163], [76, 169], [86, 181], [89.5, 197],
    [90.5, 226], [91.5, 258], [92.5, 284], [93, 306], [91, 334], [86, 361],
    [87.5, 377], [88.5, 396], [86, 413], [80, 426], [73, 429], [68.5, 421], [67.5, 405], [70, 385], [72, 363],
    [75, 334], [75, 306], [72.5, 284], [70.5, 256], [69.5, 232], [66, 214, 1],
    [66, 226, 0, "c"], [67, 246, 0, "c"], [64.5, 268, 0, "c"], [60.5, 287, 0, "b"], [57, 302, 0, "b"], [59, 318, 0, "b"],
    [64, 340], [66, 360], [64, 384], [61, 410], [59, 440], [58, 456]
  ];
  function frontOutline(cx, rc, ab) {
    var right = FRONT_HALF.map(function (p) {
      var dx = p[0] + (p[3] === "c" ? 2.6 * rc * bump(p[1], 246, 40) : 0) + (p[3] === "b" ? 2.2 * ab * bump(p[1], 302, 30) : 0);
      return [cx + dx, p[1], p[2]];
    });
    var left = right.slice(1).reverse().map(function (p) { return [2 * cx - p[0], p[1], p[2]]; });
    return smooth(right.concat(left), true, 0.5);
  }

  var LOBE = [[306, 137], [316, 144], [322, 162], [324, 200], [325, 245], [324, 278], [319, 286], [296, 292], [268, 302], [247, 309], [240, 302], [240, 268], [248, 228], [264, 188], [283, 158]];
  var NOTCHED = [[306, 137], [316, 144], [322, 162], [324, 200], [324, 234], [320, 246], [318, 260], [320, 274], [322, 283], [296, 292], [268, 302], [247, 309], [240, 302], [240, 268], [248, 228], [264, 188], [283, 158]];

  function frontAnatomy(parent, cx) {
    var bones = el("g", { opacity: "0.95" }, parent);
    var bone = { fill: "none", stroke: C.bone, "stroke-linecap": "round" };
    function line(pts, w, op, g) { return el("path", Object.assign({ d: smooth(pts, false), "stroke-width": String(w), "stroke-opacity": String(op) }, bone), g || bones); }
    for (var i = 0; i < 7; i++) {
      var y0 = 170 + i * 15, out = 52 + Math.min(i, 3) * 3 - Math.max(0, i - 4) * 4;
      [-1, 1].forEach(function (s) { line([[cx + s * 5, y0], [cx + s * 26, y0 - 6], [cx + s * out, y0 + 2], [cx + s * (out + 6), y0 + 16]], 1.6, 0.13); });
    }
    line([[cx, 156], [cx, 262]], 3, 0.16);
    [-1, 1].forEach(function (s) {
      line([[cx + s * 7, 155], [cx + s * 22, 151], [cx + s * 40, 158], [cx + s * 62, 162]], 2.2, 0.32);
      line([[cx, 263], [cx + s * 24, 272], [cx + s * 46, 284], [cx + s * 58, 298]], 1.4, 0.2);
    });
    el("path", { d: "M" + (cx - 28) + ",108 Q" + (cx - 13) + ",129 " + cx + ",129 Q" + (cx + 13) + ",129 " + (cx + 28) + ",108", fill: "none", stroke: C.line, "stroke-width": "1", "stroke-opacity": "0.35" }, bones);
    el("ellipse", { cx: String(cx), cy: "318", rx: "2", ry: "2.8", fill: "none", stroke: C.line, "stroke-width": "1", "stroke-opacity": "0.4" }, bones);

    var organs = el("g", {}, parent);
    el("path", { d: smooth([[cx - 27, 63], [cx - 21, 46], [cx, 41], [cx + 21, 46], [cx + 27, 63], [cx + 23, 79], [cx, 83], [cx - 23, 79]], true), fill: C.brain, "fill-opacity": "0.2", stroke: "#d2c0f5", "stroke-width": "0.9", "stroke-opacity": "0.5" }, organs);
    el("path", { d: "M" + cx + ",42 L" + cx + ",82", stroke: "#d2c0f5", "stroke-width": "0.8", "stroke-opacity": "0.45" }, organs);
    var air = { fill: "none", stroke: C.air, "stroke-linecap": "round", "stroke-opacity": "0.55" };
    el("path", { d: "M" + (cx - 7) + ",128 L" + (cx + 7) + ",128 L" + (cx + 5) + ",141 L" + (cx - 5) + ",141 Z", fill: C.air, "fill-opacity": "0.25", stroke: C.air, "stroke-width": "1", "stroke-opacity": "0.55" }, organs);
    el("path", Object.assign({ d: "M" + cx + ",141 L" + cx + ",197", "stroke-width": "7" }, air), organs);
    for (var ry = 145; ry < 196; ry += 5) el("path", { d: "M" + (cx - 3.5) + "," + ry + " L" + (cx + 3.5) + "," + ry, stroke: "#0b1e33", "stroke-width": "0.9", "stroke-opacity": "0.5" }, organs);
    el("path", Object.assign({ d: smooth([[cx - 2, 196], [cx - 12, 205], [cx - 24, 214]], false), "stroke-width": "4.5" }, air), organs);
    el("path", Object.assign({ d: smooth([[cx + 2, 196], [cx + 13, 207], [cx + 25, 216]], false), "stroke-width": "4.5" }, air), organs);

    function lungMap(side) { return function (p) { return [cx + side * (p[0] - 335.5) * 0.64, 152 + (p[1] - 137) * 0.73]; }; }
    function lungShape(pts, side, fissures) {
      var g = el("g", {}, organs), m = lungMap(side);
      el("path", { d: smooth(pts.map(m), true, 0.42), fill: C.lung, "fill-opacity": "0.36", stroke: C.lungLine, "stroke-width": "1.2" }, g);
      fissures.forEach(function (fz) { el("path", { d: smooth(fz.map(m), false), fill: "none", stroke: C.lungLine, "stroke-width": "0.9", "stroke-opacity": "0.55" }, g); });
      return g;
    }
    var lungR = lungShape(LOBE, 1, [[[246, 225], [272, 234], [300, 236], [323, 230]], [[241, 262], [258, 276], [276, 288]]]);
    var lungL = lungShape(NOTCHED, -1, [[[312, 205], [290, 225], [258, 258]]]);

    var heart = el("g", {}, organs), hx = cx + 8, hy = 238;
    el("path", { d: "M" + (cx - 2) + ",216 C" + (cx - 4) + ",194 " + (cx + 17) + ",190 " + (cx + 19) + ",206", fill: "none", stroke: C.heart, "stroke-width": "4.2", "stroke-opacity": "0.7", "stroke-linecap": "round" }, heart);
    el("path", { d: "M" + (cx - 13) + ",222 L" + (cx - 13) + ",194", fill: "none", stroke: "#7aa6d6", "stroke-width": "4", "stroke-opacity": "0.55", "stroke-linecap": "round" }, heart);
    el("path", { d: "M" + (hx - 20) + "," + (hy - 18) + " C" + (hx - 8) + "," + (hy - 30) + " " + (hx + 18) + "," + (hy - 24) + " " + (hx + 26) + "," + (hy - 10) + " C" + (hx + 34) + "," + (hy + 4) + " " + (hx + 30) + "," + (hy + 22) + " " + (hx + 22) + "," + (hy + 29) + " C" + (hx + 10) + "," + (hy + 27) + " " + (hx - 10) + "," + (hy + 18) + " " + (hx - 20) + "," + (hy + 6) + " C" + (hx - 28) + "," + (hy - 4) + " " + (hx - 28) + "," + (hy - 12) + " " + (hx - 20) + "," + (hy - 18) + " Z", fill: C.heart, "fill-opacity": "0.66", stroke: C.heartLine, "stroke-width": "1.1" }, heart);
    el("path", { d: "M" + (hx + 4) + "," + (hy - 22) + " C" + (hx + 2) + "," + (hy - 4) + " " + (hx + 8) + "," + (hy + 14) + " " + (hx + 20) + "," + (hy + 27), fill: "none", stroke: "#f6b0aa", "stroke-width": "0.9", "stroke-opacity": "0.6" }, heart);

    var diaph = el("path", { d: smooth([[-66, 286], [-50, 272], [-30, 266], [-12, 262], [0, 265], [12, 262], [30, 267], [50, 274], [66, 288]].map(function (p) { return [cx + p[0], p[1]]; }), false),
      fill: "none", stroke: C.gold, "stroke-width": "3.2", "stroke-linecap": "round" }, organs);
    var nerves = [
      [[cx - 9, 132], [cx - 13, 160], [cx - 17, 196], [cx - 21, 232], [cx - 27, 262]],
      [[cx + 9, 132], [cx + 14, 160], [cx + 21, 200], [cx + 38, 236], [cx + 42, 266]]
    ].map(function (pts) { return el("path", { d: smooth(pts, false), fill: "none", stroke: C.gold, "stroke-width": "1.5", "stroke-linecap": "round" }, organs); });
    return {
      organs: organs, heart: heart, diaph: diaph, nerves: nerves, pulseR: 2.3,
      lungs: [{ el: lungR, ax: cx - 30, ay: 156, k: "vFast" }, { el: lungL, ax: cx + 30, ay: 156, k: "vSlow" }],
      heartC: [hx + 4, hy + 4], diaphV: [0, 10], lungScale: [0.05, 0.085]
    };
  }

  // ------------------------------------------------------------------
  // Profile (sagittal) figure in head units: crown at (0,0), facing +x, feet towards +y.
  // ------------------------------------------------------------------
  var PROFILE_HEAD = [
    [0, 0], [0.22, 0.04], [0.36, 0.15], [0.42, 0.3], [0.44, 0.4], [0.418, 0.46], [0.45, 0.52], [0.51, 0.585], [0.47, 0.622], [0.435, 0.635],
    [0.452, 0.68], [0.43, 0.715], [0.446, 0.752], [0.41, 0.8], [0.432, 0.88], [0.4, 0.94], [0.3, 0.985], [0.17, 1.04], [0.15, 1.18], [0.19, 1.36],
    [0.34, 1.52, 0, "c"], [0.44, 1.72, 0, "c"], [0.47, 1.95, 0, "c"], [0.43, 2.25, 0, "c"], [0.38, 2.5, 0, "b"], [0.4, 2.8, 0, "b"], [0.45, 3.1, 0, "b"], [0.43, 3.4, 0, "b"]
  ];
  var LEGS_STRAIGHT = [
    [0.35, 3.72], [0.37, 4.0], [0.36, 4.6], [0.3, 5.3], [0.31, 5.55], [0.25, 6.0], [0.22, 6.6], [0.18, 7.0], [0.36, 7.12], [0.54, 7.24], [0.58, 7.34], [0.5, 7.4],
    [-0.12, 7.4], [-0.18, 7.32], [-0.13, 7.08], [-0.13, 6.85], [-0.2, 6.3], [-0.14, 5.6], [-0.2, 5.0], [-0.26, 4.3], [-0.36, 3.95], [-0.4, 3.7]
  ];
  var LEGS_SEATED = [
    [0.4, 3.62], [0.8, 3.6], [1.5, 3.62], [1.95, 3.66], [2.1, 3.8], [2.08, 4.1], [2.02, 4.8], [1.98, 5.55], [2.22, 5.66], [2.42, 5.78], [2.42, 5.86],
    [1.86, 5.88], [1.78, 5.8], [1.8, 5.55], [1.74, 4.9], [1.7, 4.2], [1.5, 4.06], [0.7, 4.1], [-0.2, 4.08], [-0.36, 3.9], [-0.4, 3.62]
  ];
  var PROFILE_BACK = [
    [-0.32, 3.35], [-0.27, 3.0], [-0.31, 2.5], [-0.38, 2.0], [-0.36, 1.6], [-0.24, 1.36], [-0.15, 1.18], [-0.18, 1.0], [-0.28, 0.88], [-0.4, 0.68],
    [-0.43, 0.45], [-0.37, 0.22], [-0.22, 0.06]
  ];
  function profileOutline(seated, rc, ab) {
    var pts = PROFILE_HEAD.map(function (p) {
      var dx = (p[3] === "c" ? 0.06 * rc * bump(p[1], 1.9, 0.55) : 0) + (p[3] === "b" ? 0.09 * ab * bump(p[1], 2.95, 0.55) : 0);
      return [p[0] + dx, p[1], p[2]];
    });
    return smooth(pts.concat(seated ? LEGS_SEATED : LEGS_STRAIGHT, PROFILE_BACK), true, 0.5);
  }
  var ARM_SIDE = { sk: [[-0.04, 1.48], [-0.06, 2.68], [0.0, 3.62], [0.04, 4.12]], w: [0.165, 0.11, 0.08, 0.095] };

  function profileAnatomy(parent, opts) {
    var o = opts || {};
    var bones = el("g", {}, parent), bone = { fill: "none", stroke: C.bone, "stroke-linecap": "round" };
    el("path", Object.assign({ d: smooth([[-0.1, 0.9], [-0.07, 1.15], [-0.1, 1.42], [-0.2, 1.75], [-0.26, 2.15], [-0.24, 2.55], [-0.17, 2.95], [-0.2, 3.35], [-0.3, 3.7]], false),
      "stroke-width": "4.5", "stroke-opacity": "0.22", "stroke-dasharray": "3.2 1.6" }, bone), bones);
    for (var i = 0; i < 7; i++) {
      var y0 = 1.62 + i * 0.12;
      el("path", Object.assign({ d: smooth([[-0.25, y0], [-0.02, y0 + 0.1 + i * 0.01], [0.24, y0 + 0.22 + i * 0.01], [0.38, y0 + 0.26]], false), "stroke-width": "1.4", "stroke-opacity": "0.13" }, bone), bones);
    }
    el("path", Object.assign({ d: smooth([[-0.06, 1.38], [0.08, 1.37], [0.2, 1.42]], false), "stroke-width": "2.2", "stroke-opacity": "0.3" }, bone), bones);
    el("ellipse", { cx: "-0.08", cy: "0.56", rx: "0.055", ry: "0.1", fill: "none", stroke: C.line, "stroke-width": "1", "stroke-opacity": "0.45" }, bones);

    var organs = el("g", {}, parent);
    el("path", { d: smooth([[-0.36, 0.42], [-0.3, 0.18], [-0.08, 0.07], [0.18, 0.1], [0.33, 0.23], [0.37, 0.39], [0.29, 0.49], [0.1, 0.53], [-0.06, 0.57], [-0.2, 0.62], [-0.33, 0.66], [-0.4, 0.56]], true),
      fill: C.brain, "fill-opacity": o.brainOpacity || "0.24", stroke: "#d2c0f5", "stroke-width": "1", "stroke-opacity": "0.6" }, organs);
    el("path", { d: smooth([[-0.06, 0.56], [-0.05, 0.72], [-0.07, 0.88]], false), fill: "none", stroke: "#d2c0f5", "stroke-width": "2.2", "stroke-opacity": "0.4" }, organs);
    var air = { fill: "none", stroke: C.air, "stroke-linecap": "round", "stroke-linejoin": "round", "stroke-width": "3.4", "stroke-opacity": "0.75" };
    el("path", Object.assign({ d: smooth([[0.45, 0.6], [0.3, 0.565], [0.12, 0.56], [0.04, 0.6], [0.03, 0.7]], false) }, air), organs);
    el("path", Object.assign({ d: smooth([[0.42, 0.716], [0.28, 0.72], [0.12, 0.74], [0.04, 0.76]], false), "stroke-width": "2", "stroke-opacity": "0.45" }, air), organs);
    var oro = el("path", Object.assign({ d: smooth([[0.03, 0.7], [0.035, 0.82], [0.06, 0.94]], false), "stroke-width": "4" }, air), organs);
    el("path", Object.assign({ d: smooth([[0.06, 0.94], [0.1, 1.06], [0.09, 1.3], [0.06, 1.55], [0.02, 1.74]], false) }, air), organs);

    var lung = el("g", {}, organs);
    el("path", { d: smooth([[0.06, 1.36], [0.22, 1.5], [0.34, 1.72], [0.38, 2.0], [0.35, 2.3], [0.28, 2.42], [0.12, 2.34], [-0.06, 2.4], [-0.19, 2.54], [-0.26, 2.56], [-0.3, 2.3], [-0.3, 1.9], [-0.23, 1.6], [-0.08, 1.42]], true, 0.45),
      fill: C.lung, "fill-opacity": "0.34", stroke: C.lungLine, "stroke-width": "1.2" }, lung);
    el("path", { d: smooth([[-0.27, 1.68], [-0.04, 1.98], [0.2, 2.36]], false), fill: "none", stroke: C.lungLine, "stroke-width": "0.9", "stroke-opacity": "0.55" }, lung);
    el("path", { d: smooth([[0.12, 1.78], [0.02, 1.86], [-0.08, 1.92]], false), fill: "none", stroke: C.air, "stroke-width": "2.2", "stroke-opacity": "0.5", "stroke-linecap": "round" }, lung);

    var heart = el("g", {}, organs);
    el("path", { d: smooth([[0.12, 1.94], [0.1, 1.72], [-0.06, 1.66], [-0.15, 1.82], [-0.16, 2.2], [-0.16, 2.62]], false), fill: "none", stroke: C.heart, "stroke-width": "3.6", "stroke-opacity": "0.6", "stroke-linecap": "round" }, heart);
    el("path", { d: smooth([[0.08, 1.93], [0.22, 1.86], [0.35, 1.97], [0.4, 2.17], [0.35, 2.33], [0.22, 2.38], [0.1, 2.3], [0.04, 2.1]], true),
      fill: C.heart, "fill-opacity": "0.66", stroke: C.heartLine, "stroke-width": "1.1" }, heart);
    var diaph = el("path", { d: smooth([[0.39, 2.5], [0.28, 2.36], [0.08, 2.3], [-0.1, 2.38], [-0.21, 2.52], [-0.26, 2.7]], false), fill: "none", stroke: C.gold, "stroke-width": "3.2", "stroke-linecap": "round" }, organs);
    var nerves = [el("path", { d: smooth([[-0.05, 1.06], [0.0, 1.4], [0.07, 1.82], [0.1, 2.3]], false), fill: "none", stroke: C.gold, "stroke-width": "1.5", "stroke-linecap": "round" }, organs)];
    return {
      organs: organs, heart: heart, diaph: diaph, nerves: nerves, oro: oro, pulseR: 0.042,
      lungs: [{ el: lung, ax: 0.0, ay: 1.4, k: "vMean" }], heartC: [0.22, 2.12], diaphV: [0, 0.17], lungScale: [0.05, 0.08]
    };
  }

  root.PhrenicBody2D = {
    el: el, smooth: smooth, limb: limb, colors: C, glassBody: glassBody, glassLimb: glassLimb,
    frontOutline: frontOutline, frontAnatomy: frontAnatomy,
    profileOutline: profileOutline, profileAnatomy: profileAnatomy, ARM_SIDE: ARM_SIDE
  };
})(window);

