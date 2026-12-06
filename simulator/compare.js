/* Compare workspace: two live engines on one clock. Condition A in teal, Condition B in
   terracotta, overlaid or side by side, with a flow-volume loop and a table of differences. */
(function () {
  "use strict";
  var C = window.PhrenicCatalog, Live = window.BreathLive, PL = window.PhrenicPlot, T = window.PhrenicTheme, S = window.BreathSim, App = window.Phrenic;
  function $(id) { return document.getElementById(id); }
  function fix(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  var st = { a: "quiet_rest", b: "moderate_bronchoconstriction", layout: "overlay", paused: false, speed: 1, show: "b" };
  var A = null, B = null, clock = 0, lastTs = null, ranges = {}, lastLower = 0, active = false;
  var COL = { a: T.air[0], b: T.alt[0] };

  var ROWS = [
    { key: "rate", label: "Breathing rate", sub: "breaths per minute", d: 1, pct: true },
    { key: "vt", label: "Tidal volume", sub: "litres per breath", d: 2, pct: true },
    { key: "tptef", label: "tPTEF/Te", sub: "timing of peak expiratory flow", d: 2, pct: true },
    { key: "vee", label: "End-expiratory air trapping", sub: "litres above the relaxed volume", d: 2, unit: " L" },
    { key: "pmus", label: "Peak phrenic effort", sub: "P_mus, cmH\u2082O", d: 1, pct: true },
    { key: "slope", label: "Capnogram phase III slope", sub: "CO\u2082 rise while breathing out, mmHg/s", d: 1 }
  ];

  function shortName(s) { s = s.split(",")[0]; return s.length > 20 ? s.slice(0, 19) + "\u2026" : s; }
  // A preset narrows the airways when its resistance or regional unevenness is raised above quiet rest.
  function narrowed(id) {
    var p = S.PRESETS[id], q = S.PRESETS.quiet_rest;
    return p.resistance_cmh2o_s_l > q.resistance_cmh2o_s_l * 1.4 || p.ventilation_heterogeneity > 0.2;
  }
  function setCallouts() {
    var na = narrowed(st.a), nb = narrowed(st.b), air;
    if (nb && !na) air = { label: "Small airways", sub: "narrowed (terracotta)", tone: "alt" };
    else if (na && !nb) air = { label: "Small airways", sub: "narrowed (teal)", tone: "air" };
    else if (na && nb) air = { label: "Small airways", sub: "narrowed in both", tone: "air" };
    else air = { label: "Left airways & vessels", tone: "air" };
    App.stage.setCallouts([
      Object.assign({ id: "airways", at: "bronchi_l", rel: [0.5, -0.25, 0.2], side: "right", dy: -10 }, air),
      { id: "phrenic", label: "Phrenic nerve", tone: "drive", at: "phrenicR", side: "left", dy: -30 },
      { id: "diaphragm", label: "Diaphragm", tone: "drive", at: "diaphragm", rel: [-0.5, 0.45, 0.6], side: "left", dy: 20 }
    ]);
  }

  function spanS() { return C.LONG_PRESETS[st.a] || C.LONG_PRESETS[st.b] ? 60 : 12; }

  function start() {
    A = new Live(C.liveParams(st.a)); B = new Live(C.liveParams(st.b));
    clock = spanS() > 12 ? 95 : 62;
    A.advanceTo(clock); B.advanceTo(clock);
    lastTs = null; ranges = {};
    syncUI();
    if (active) setCallouts();
  }

  // Slope of the alveolar plateau: a straight-line fit over the middle of each expiration,
  // shifted by the sampling delay, median over recent ordinary breaths.
  function phase3Slope(s) {
    var fs = s.fs, d = Math.round(s.p.capno_delay_s * fs), out = [];
    s.breaths.filter(function (b) { return !b.sigh; }).slice(-6).forEach(function (b) {
      if (b.hi + d >= s.n - 1) return;
      var k, pk = b.lo, pv = -Infinity, es = b.hi;
      for (k = b.lo; k <= b.hi; k++) { var f = s.flow.get(k); if (f > pv) { pv = f; pk = k; } }
      for (k = pk; k <= b.hi; k++) if (s.flow.get(k) <= 0) { es = k; break; }
      var te = b.hi - es;
      if (te < 0.6 * fs) return;
      var i0 = es + d + Math.round(0.35 * te), i1 = b.hi + d - Math.round(0.1 * te), n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (var i = i0; i <= i1; i++) { var x = (i - i0) / fs, y = s.capno.get(i); n++; sx += x; sy += y; sxx += x * x; sxy += x * y; }
      if (n > 2) out.push((n * sxy - sx * sy) / (n * sxx - sx * sx));
    });
    return out.length ? S.median(out) : NaN;
  }
  function summary(s) { var m = s.summary(); m.vee = Math.max(0, m.vee); m.slope = phase3Slope(s); return m; }

  function syncUI() {
    $("cmpA").value = st.a; $("cmpB").value = st.b;
    document.querySelectorAll("#cmpLayout [data-layout]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.layout === st.layout)); });
    document.querySelectorAll("#cmpShow [data-show]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.show === st.show)); });
    $("wsCompare").classList.toggle("side", st.layout === "side");
    $("cmpPause").textContent = st.paused ? "Resume" : "Pause";
    var la = C.label(st.a), lb = C.label(st.b);
    document.querySelectorAll(".lg-a").forEach(function (el) { el.textContent = la; });
    document.querySelectorAll(".lg-b").forEach(function (el) { el.textContent = lb; });
    $("cmpThA").textContent = la;
    $("cmpThB").textContent = lb;
    $("cmpShowA").textContent = shortName(la);
    $("cmpShowB").textContent = shortName(lb);
  }

  function lastBreaths(win, n) { return win.breaths.slice(-n); }
  function loopSegs(win, color) {
    var bs = lastBreaths(win, 3);
    return bs.map(function (b, i) {
      var last = i === bs.length - 1;
      return { xs: win.volume, ys: win.flow, lo: b.lo, hi: b.hi, color: color, alpha: last ? 1 : 0.25, width: last ? 2 : 1.1 };
    });
  }
  function bounds(list) {
    var xr = [Infinity, -Infinity], yr = [Infinity, -Infinity];
    list.forEach(function (sg) { for (var i = sg.lo; i <= sg.hi; i++) { xr[0] = Math.min(xr[0], sg.xs[i]); xr[1] = Math.max(xr[1], sg.xs[i]); yr[0] = Math.min(yr[0], sg.ys[i]); yr[1] = Math.max(yr[1], sg.ys[i]); } });
    return isFinite(xr[0]) ? [xr, yr] : null;
  }

  function draw() {
    var sp = spanS(), wa = A.window(sp, 0.02), wb = B.window(sp, 0.02);
    var fa = { t: wa.time, y: wa.flow, color: COL.a, width: 1.8 }, fb = { t: wb.time, y: wb.flow, color: COL.b, width: 1.8 };
    var va = { t: wa.time, y: wa.volume, color: COL.a, width: 1.8 }, vb = { t: wb.time, y: wb.volume, color: COL.b, width: 1.8 };
    var flowR = PL.steady(ranges, "flow", PL.rangeVis([fa, fb], 0, sp)), volR = PL.steady(ranges, "vol", PL.rangeVis([va, vb], 0, sp));
    if (st.layout === "overlay") {
      PL.chart($("cmpFlow"), { height: 150, span: sp, zero: true, yRange: flowR, series: [fa, fb] });
      PL.chart($("cmpVol"), { height: 150, span: sp, yRange: volR, xLabel: "Time (s)", series: [va, vb] });
    } else {
      PL.chart($("cmpFlowA"), { height: 130, span: sp, zero: true, yRange: flowR, series: [fa] });
      PL.chart($("cmpVolA"), { height: 130, span: sp, yRange: volR, xLabel: "Time (s)", series: [va] });
      PL.chart($("cmpFlowB"), { height: 130, span: sp, zero: true, yRange: flowR, series: [fb] });
      PL.chart($("cmpVolB"), { height: 130, span: sp, yRange: volR, xLabel: "Time (s)", series: [vb] });
    }
    // Both loops share axes so the earlier peak and higher end-expiratory volume of B read directly.
    var sa = loopSegs(wa, COL.a), sb = loopSegs(wb, COL.b), ba = bounds(sa.concat(sb));
    var lo = { xLabel: "Lung volume above rest (L)", yLabel: "Flow (L/s), breathing in up", xFromZero: true, height: 260 };
    if (ba) { lo.xRange = PL.steady(ranges, "lx", ba[0]); lo.yRange = PL.steady(ranges, "ly", ba[1]); }
    if (st.layout === "overlay") PL.loop($("cmpLoop"), Object.assign({ segments: sa.concat(sb) }, lo));
    else { PL.loop($("cmpLoop"), Object.assign({ segments: sa }, lo)); PL.loop($("cmpLoopB"), Object.assign({ segments: sb }, lo)); }
  }

  function badge(row, a, b) {
    if (!isFinite(a) || !isFinite(b)) return '<span class="delta flat">\u2013</span>';
    var dlt = b - a, txt = (dlt >= 0 ? "+" : "") + fix(dlt, row.d) + (row.unit || "");
    var pct = row.pct && Math.abs(a) > 1e-6 ? dlt / Math.abs(a) * 100 : null;
    if (pct !== null) txt += " (" + (pct >= 0 ? "+" : "") + fix(pct, 0) + "%)";
    var big = pct !== null ? Math.abs(pct) >= 5 : Math.abs(dlt) >= Math.pow(10, -row.d) * 5;
    return '<span class="delta ' + (big ? "big" : "flat") + '">' + txt + '</span>';
  }
  function table(ma, mb) {
    $("cmpTbody").innerHTML = ROWS.map(function (r) {
      return '<tr><th scope="row">' + r.label + '<small>' + r.sub + '</small></th><td>' + fix(ma[r.key], r.d) + (r.unit || "") + '</td><td>' +
        fix(mb[r.key], r.d) + (r.unit || "") + '</td><td>' + badge(r, ma[r.key], mb[r.key]) + '</td></tr>';
    }).join("");
    var dv = mb.vee - ma.vee;
    $("cmpEelv").innerHTML = '<h3>Air left at the end of each breath</h3>' +
      '<p><i class="dot a"></i>' + C.label(st.a) + '<b>' + fix(ma.vee, 2) + ' L</b></p>' +
      '<p><i class="dot b"></i>' + C.label(st.b) + '<b>' + fix(mb.vee, 2) + ' L</b></p>' +
      '<p class="d">Difference<b>' + (dv >= 0 ? "+" : "") + fix(dv, 2) + ' L</b></p>';
  }

  function frame(ts) {
    if (!A) return;
    var dt = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    if (!st.paused) { clock += dt * st.speed; A.advanceTo(clock); B.advanceTo(clock); }
    draw();
    var s = st.show === "a" ? A : B, f = s.anatomyFrame();
    if (f) { f.pmusPeak = s.basePmax; App.stage.update(f); }
    if (ts - lastLower > 400) { lastLower = ts; table(summary(A), summary(B)); }
  }

  // Wiring
  $("cmpA").innerHTML = C.presetOptions(); $("cmpB").innerHTML = C.presetOptions();
  $("cmpA").addEventListener("change", function (e) { st.a = e.target.value; start(); App.updateHash(); });
  $("cmpB").addEventListener("change", function (e) { st.b = e.target.value; start(); App.updateHash(); });
  document.querySelectorAll("#cmpLayout [data-layout]").forEach(function (b) {
    b.addEventListener("click", function () { st.layout = b.dataset.layout; syncUI(); ranges = {}; App.updateHash(); });
  });
  document.querySelectorAll("#cmpShow [data-show]").forEach(function (b) { b.addEventListener("click", function () { st.show = b.dataset.show; syncUI(); }); });
  $("cmpPause").addEventListener("click", function () { st.paused = !st.paused; lastTs = null; syncUI(); });
  $("cmpSpeed").addEventListener("change", function (e) { st.speed = Number(e.target.value); });

  App.register("compare", {
    title: "Compare",
    activate: function (p) {
      var changed = !A;
      if (p.a && C.isPreset(p.a) && p.a !== st.a) { st.a = p.a; changed = true; }
      if (p.b && C.isPreset(p.b) && p.b !== st.b) { st.b = p.b; changed = true; }
      if (p.layout === "overlay" || p.layout === "side") st.layout = p.layout;
      if (changed) start(); else syncUI();
      App.stage.defaultView();
      active = true;
      setCallouts();
      App.stage.highlight(null);
      lastTs = null; ranges = {}; lastLower = 0;
    },
    deactivate: function () { active = false; },
    frame: frame,
    resize: function () { ranges = {}; },
    hash: function () { return { a: st.a, b: st.b, layout: st.layout }; }
  });
})();
