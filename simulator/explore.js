/* Explore workspace: a guided view for any audience. The 3D stage on the left, and on
   the right a plain-English caption, airflow and phrenic effort traces, three headline
   numbers, four scenarios and two sliders. */
(function () {
  "use strict";
  var C = window.PhrenicCatalog, Live = window.BreathLive, PL = window.PhrenicPlot, T = window.PhrenicTheme, A = window.PhrenicAnatomy, App = window.Phrenic;
  function $(id) { return document.getElementById(id); }
  function fix(x, d) { return isFinite(x) ? Number(x).toFixed(d) : "\u2013"; }

  var STORIES = {
    quiet: { label: "Quiet breathing", title: "Quiet breathing", preset: "quiet_rest", narrowing: 0, span: 12,
      lede: "Each breath starts with a burst from the phrenic nerve. The diaphragm contracts and flattens, the chest widens and air flows in. Breathing out is passive: the stretched lungs spring back." },
    asthma: { label: "Airway narrowing", title: "Airway narrowing (asthma)", preset: "quiet_rest", narrowing: 0.7, span: 12,
      lede: "Narrowed small airways slow passive emptying during exhalation. Peak flow arrives earlier and air stays trapped at end expiration." },
    sighs: { label: "Sighs & holds", title: "Sighs and breath holds", preset: "quiet_rest", narrowing: 0, span: 30,
      lede: "A sigh is a breath about twice the usual size, followed by a short pause. In a breath hold the airway closes, the diaphragm stops pulling and airflow falls to zero." },
    apnoea: { label: "Sleep apnoea", title: "Obstructive sleep apnoea", preset: "obstructive_apnoea", narrowing: 0, span: 60,
      lede: "In sleep the upper airway can collapse. The diaphragm keeps pulling, harder with each effort, yet no air moves until a brief arousal reopens the airway." }
  };
  var ORDER = ["quiet", "asthma", "sighs", "apnoea"];
  var PHASE = {
    in: ["Breathing in", "The phrenic nerve fires, the diaphragm contracts and air flows in."],
    out: ["Breathing out", "The diaphragm relaxes and the stretched lungs spring back."],
    outNarrow: ["Breathing out", "The diaphragm relaxes, but narrowed airways slow the emptying."],
    pause: ["Pause", "The lungs rest at their relaxed volume until the next burst of drive."],
    occluded: ["Airway closed", "The diaphragm pulls against a collapsed airway, so no air moves."],
    closed: ["Breath held", "The airway is shut, effort stops and airflow falls to zero."]
  };

  var st = { story: "quiet", narrowing: 0, rate: 14 };
  var stream = null, clock = 0, lastTs = null, ranges = {}, lastLower = 0, phaseKey = "", nextEvent = 0, eventIdx = 0;

  function story() { return STORIES[st.story]; }
  function defaultRate(id) { var sd = window.BreathSim.SHARED_DEFAULTS[id]; return sd && sd.rate_bpm ? sd.rate_bpm : C.DEFAULT_BREATH.rate_bpm; }
  function params() {
    var over = { rate_bpm: st.rate };
    if (st.narrowing > 0) C.applyNarrowing(over, st.narrowing);
    return C.liveParams(story().preset, over);
  }
  function start() {
    stream = new Live(params());
    clock = 62; stream.advanceTo(clock);
    lastTs = null; ranges = {}; phaseKey = ""; nextEvent = clock + 1; eventIdx = 0;
  }

  function setStory(id, keepValues) {
    st.story = id;
    if (!keepValues) { st.narrowing = story().narrowing; st.rate = defaultRate(story().preset); }
    syncUI(); start(); setCallouts(); App.updateHash();
  }

  function syncUI() {
    var s = story();
    $("exTitle").textContent = s.title;
    $("exLede").textContent = s.lede;
    document.querySelectorAll("#exStories [data-story]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.story === st.story)); });
    $("exNarrow").value = st.narrowing; $("exNarrowVal").textContent = fix(st.narrowing, 2);
    $("exRate").value = st.rate; $("exRateVal").textContent = fix(st.rate, 1) + " /min";
    App.fill($("wsExplore"));
  }

  function setCallouts() {
    App.stage.setCallouts([
      { id: "phrenic", label: "Phrenic nerve", sub: "drive", tone: "drive", at: "phrenicR", side: "left", dy: -24 },
      { id: "vagus", label: "Vagus nerve", sub: "heart rate", tone: "heart", at: "vagusL", side: "right", dy: -34 },
      { id: "airways", label: st.narrowing > 0.05 ? "Narrowed airways" : "Airways", tone: "air", at: "bronchi_l", rel: [0.5, -0.25, 0.2], side: "right", dy: 16 },
      { id: "diaphragm", label: "Diaphragm", tone: "drive", at: "diaphragm", rel: [-0.5, 0.45, 0.6], side: "left", dy: 20 }
    ], function (kind, c) {
      var fig = c.tone === "air" ? "exFlowFig" : c.tone === "drive" ? "exPmusFig" : null;
      if (fig) $(fig).classList.toggle("emph", kind === "enter");
    });
  }

  // Expiratory peak of each finished breath, marked on the airflow trace.
  function expiratoryPeaks(win) {
    var out = [];
    win.breaths.forEach(function (b) {
      var lo = Math.max(0, b.lo), hi = Math.min(win.n - 1, b.hi), k, pk = lo, pv = -Infinity, es = hi, mv = Infinity, mk = -1;
      for (k = lo; k <= hi; k++) if (win.flow[k] > pv) { pv = win.flow[k]; pk = k; }
      for (k = pk; k <= hi; k++) if (win.flow[k] <= 0) { es = k; break; }
      for (k = es; k <= hi; k++) if (win.flow[k] < mv) { mv = win.flow[k]; mk = k; }
      if (mk >= 0 && mv < -0.05) out.push(mk);
    });
    return out;
  }

  function draw() {
    var s = story(), win = stream.window(s.span, 0.02), air = T.air[0], drive = T.drive[0];
    var g = PL.chart($("exFlow"), { height: 150, span: s.span, zero: true, steady: [ranges, "flow"],
      series: [{ t: win.time, y: win.flow, color: air, width: 1.8, fillBelow: 0, fillColor: T.rgba(air, 0.12) }] });
    expiratoryPeaks(win).forEach(function (k) {
      g.ctx.fillStyle = "#fff"; g.ctx.strokeStyle = air; g.ctx.lineWidth = 1.5;
      g.ctx.beginPath(); g.ctx.arc(g.X(win.time[k]), g.Y(win.flow[k]), 3.2, 0, 2 * Math.PI); g.ctx.fill(); g.ctx.stroke();
    });
    PL.chart($("exPmus"), { height: 130, span: s.span, steady: [ranges, "pmus"], xLabel: "Time (s)",
      series: [{ t: win.time, y: win.pmus, color: drive, width: 1.8 }] });
  }

  function caption(f) {
    var key = A.phaseOf(f);
    if (key === "out" && st.narrowing > 0.15) key = "outNarrow";
    if (key === phaseKey) return;
    phaseKey = key;
    var p = PHASE[key];
    $("exPhase").innerHTML = '<span class="phase-dot ph-' + key + '"></span><strong>' + p[0] + '.</strong> ' + p[1];
  }

  function frame(ts) {
    if (!stream) return;
    var dt = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    clock += dt;
    // Sighs & holds: alternate the two events every few breaths.
    if (st.story === "sighs" && clock >= nextEvent) {
      stream.trigger(eventIdx % 2 ? "hold" : "sigh");
      nextEvent = clock + (eventIdx % 2 ? 18 : 12); eventIdx++;
    }
    stream.advanceTo(clock);
    draw();
    var f = stream.anatomyFrame();
    if (f) { f.pmusPeak = stream.basePmax; App.stage.update(f); caption(f); }
    if (ts - lastLower > 300) {
      lastLower = ts;
      var sm = stream.summary();
      $("exRateNum").textContent = fix(sm.rate, 1);
      $("exTptefNum").textContent = fix(sm.tptef, 2);
      $("exTrapNum").textContent = fix(Math.max(0, sm.vee), 2);
    }
  }

  // Wiring
  $("exStories").innerHTML = ORDER.map(function (id) { return '<button type="button" data-story="' + id + '">' + STORIES[id].label + '</button>'; }).join("");
  document.querySelectorAll("#exStories [data-story]").forEach(function (b) { b.addEventListener("click", function () { setStory(b.dataset.story); }); });
  $("exNarrow").addEventListener("input", function (e) {
    var was = st.narrowing > 0.05;
    st.narrowing = Number(e.target.value); syncUI();
    if (stream) stream.p = params();
    if (was !== st.narrowing > 0.05) setCallouts();
    App.updateHash();
  });
  $("exRate").addEventListener("input", function (e) { st.rate = Number(e.target.value); syncUI(); if (stream) stream.p = params(); App.updateHash(); });
  [["exFlowFig", "air"], ["exPmusFig", "drive"]].forEach(function (p) {
    $(p[0]).addEventListener("pointerenter", function () { App.stage.highlight(p[1]); });
    $(p[0]).addEventListener("pointerleave", function () { App.stage.highlight(null); });
  });

  App.register("explore", {
    title: "Explore",
    activate: function (prm) {
      var id = STORIES[prm.story] ? prm.story : st.story, changed = id !== st.story || !stream;
      if (changed) { st.story = id; st.narrowing = story().narrowing; st.rate = defaultRate(story().preset); }
      if (prm.narrowing !== undefined && isFinite(+prm.narrowing)) { st.narrowing = Math.max(0, Math.min(1, +prm.narrowing)); changed = true; }
      if (prm.rate !== undefined && isFinite(+prm.rate)) { st.rate = Math.max(6, Math.min(30, +prm.rate)); changed = true; }
      syncUI();
      if (changed) start(); else stream.p = params();
      App.stage.defaultView(); setCallouts(); App.stage.highlight(null);
      lastTs = null; ranges = {}; phaseKey = "";
    },
    deactivate: function () {},
    frame: frame,
    resize: function () { ranges = {}; },
    hash: function () {
      var h = { story: st.story }, s = story();
      if (Math.abs(st.narrowing - s.narrowing) > 1e-9) h.narrowing = st.narrowing.toFixed(2);
      if (Math.abs(st.rate - defaultRate(s.preset)) > 1e-9) h.rate = String(st.rate);
      return h;
    }
  });
})();
