/* Compare workspace: two live engines on one clock. First preset in teal, second preset in
   terracotta, overlaid or side by side, with a flow-volume loop and a table of differences. */
(function () {
  "use strict";
  var C = window.PhrenicCatalog, Live = window.BreathLive, PL = window.PhrenicPlot, T = window.PhrenicTheme, S = window.BreathSim, App = window.Phrenic;
  function $(id) { return document.getElementById(id); }
  function fix(x, d) { return isFinite(x) ? Number(x).toFixed(d).replace("-", "\u2212") : "\u2013"; }

  var st = { a: "quiet_rest", b: "moderate_bronchoconstriction", layout: "overlay", paused: false, speed: 1 };
  var A = null, B = null, clock = 0, lastTs = null, ranges = {}, lastLower = 0;
  var COL = { a: T.air[0], b: T.alt[0] };

  var ROWS = [
    { key: "rate", label: "Breathing rate", sub: "breaths per minute", d: 1, pct: true },
    { key: "vt", label: "Tidal volume", sub: "litres per breath", d: 2, pct: true },
    { key: "tptef", label: "tPTEF/Te", sub: "timing of peak expiratory flow", d: 2, pct: true },
    { key: "vee", label: "Air trapping (Vee)", sub: "litres above the relaxed volume", d: 2, unit: " L" },
    { key: "pmus", label: "Peak phrenic effort", sub: "P_mus, cmH\u2082O", d: 1, pct: true },
    { key: "slope", label: "Phase III slope", sub: "CO\u2082 rise while breathing out, mmHg/s", d: 1 }
  ];

  function spanS() { return C.LONG_PRESETS[st.a] || C.LONG_PRESETS[st.b] ? 60 : 12; }

  function start() {
    A = new Live(C.liveParams(st.a)); B = new Live(C.liveParams(st.b));
    clock = spanS() > 12 ? 95 : 62;
    A.advanceTo(clock); B.advanceTo(clock);
    lastTs = null; ranges = {};
    syncUI();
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
    $("wsCompare").classList.toggle("side", st.layout === "side");
    $("cmpPause").textContent = st.paused ? "Resume" : "Pause";
    var la = C.label(st.a), lb = C.label(st.b);
    document.querySelectorAll(".lg-a").forEach(function (el) { el.textContent = la; });
    document.querySelectorAll(".lg-b").forEach(function (el) { el.textContent = lb; });
    $("cmpThA").innerHTML = '<i class="dot a"></i>' + la;
    $("cmpThB").innerHTML = '<i class="dot b"></i>' + lb;
  }

  function lastBreaths(win, n) { return win.breaths.slice(-n); }
  function loopSegs(win, color, x, y) {
    var bs = lastBreaths(win, 3);
    return bs.map(function (b, i) {
      var last = i === bs.length - 1;
      return { xs: win[x], ys: win[y], lo: b.lo, hi: b.hi, color: color, alpha: last ? 1 : 0.25, width: last ? 2 : 1.1 };
    });
  }
  function draw() {
    var sp = spanS(), wa = A.window(sp, 0.02), wb = B.window(sp, 0.02);
    [["Flow","flow"], ["Vol","volume"], ["Capno","capno"]].forEach(function (item) {
      var k = item[1], sa = {t:wa.time,y:wa[k],color:COL.a,width:1.8}, sb = {t:wb.time,y:wb[k],color:COL.b,width:1.8};
      var r = PL.steady(ranges, k, PL.rangeVis([sa,sb], 0, sp));
      function plot(suffix, series) {
        PL.chart($("cmp" + item[0] + suffix), {height: 170, span: sp, zero:k==="flow", yRange:r, xLabel:"Time (s)", series:series});
      }
      if (st.layout === "overlay") plot("", [sa,sb]); else { plot("A",[sa]); plot("B",[sb]); }
    });
    [["cmpLoop","volume","flow","Volume above rest (L)","Flow (L/s), breathing in up"], ["cmpKm","ab","rc","Abdomen band (L)","Chest band (L)"]].forEach(function (v) {
      var segs = loopSegs(wa,COL.a,v[1],v[2]).concat(loopSegs(wb,COL.b,v[1],v[2]));
      PL.loop($(v[0]), {segments:segs, xLabel:v[3], yLabel:v[4], xFromZero:v[1]==="volume", height:260, steady:[ranges,v[0]]});
    });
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
    var tbody = $("cmpTbody");
    if (!tbody.children.length) {
      tbody.innerHTML = ROWS.map(function (r) {
        var tip = {tptef:"tptef",vee:"vee",pmus:"pmus",slope:"slope"}[r.key];
        return '<tr><th scope="row">' + r.label + (tip ? ' <span data-info="' + tip + '"></span>' : '') + '<small>' + r.sub + '</small></th><td></td><td></td><td></td></tr>';
      }).join("");
      App.info.enhance(tbody);
    }
    ROWS.forEach(function (r, i) {
      var cells = tbody.children[i].cells;
      cells[1].textContent = fix(ma[r.key],r.d) + (r.unit || "");
      cells[2].textContent = fix(mb[r.key],r.d) + (r.unit || "");
      cells[3].innerHTML = badge(r,ma[r.key],mb[r.key]);
    });

  }

  function frame(ts) {
    if (!A) return;
    var dt = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    if (!st.paused) { clock += dt * st.speed; A.advanceTo(clock); B.advanceTo(clock); }
    draw();
    if (ts - lastLower > 400) { lastLower = ts; table(summary(A), summary(B)); }
  }

  // Wiring
  $("cmpA").innerHTML = C.presetOptions(); $("cmpB").innerHTML = C.presetOptions();
  $("cmpA").addEventListener("change", function (e) { st.a = e.target.value; start(); App.updateHash(); });
  $("cmpB").addEventListener("change", function (e) { st.b = e.target.value; start(); App.updateHash(); });
  document.querySelectorAll("#cmpLayout [data-layout]").forEach(function (b) {
    b.addEventListener("click", function () { st.layout = b.dataset.layout; syncUI(); ranges = {}; App.updateHash(); });
  });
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
      lastTs = null; ranges = {}; lastLower = 0;
    },
    deactivate: function () {},
    frame: frame,
    resize: function () { ranges = {}; },
    hash: function () { return { a: st.a, b: st.b, layout: st.layout }; }
  });
})();
