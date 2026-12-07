/* Explore: domain-matched recordings alongside the physiology they cannot directly measure. */
(function () {
  "use strict";
  var C = window.PhrenicCatalog, Live = window.BreathLive, PL = window.PhrenicPlot,
    T = window.PhrenicTheme, A = window.PhrenicAnatomy, App = window.Phrenic;
  function $(id) { return document.getElementById(id); }
  function fix(x, d) { return isFinite(x) ? Number(x).toFixed(d) : "–"; }

  var STORIES = {
    pulmonary: { span: 16, states: {
      quiet: ["Quiet rest", "quiet_rest", "Spirometry measures air moving through the mouth; capnography measures the CO₂ in exhaled gas."],
      mild: ["Mild narrowing", "mild_bronchoconstriction", "Small airway narrowing slows exhalation and changes the capnogram plateau."],
      moderate: ["Moderate narrowing", "moderate_bronchoconstriction", "Air trapping increases as narrowed airways empty more slowly. Muscle effort and lung volume reveal what flow alone misses."],
      speech: ["Speech phrasing", "speech_breathing", "Short inspirations replenish air for prolonged, braked expirations resembling spoken phrases."]
    }},
    sleep: { span: 60, note: "Prescribed sleep-breathing patterns with causal two-pool CO₂ and alveolar O₂ / Severinghaus SpO₂ (12 s peripheral probe delay).", states: {
      nrem: ["NREM sleep", "nrem_sleep", "Compare the nonlinear nasal pressure signal, thermal airflow and chest/abdomen displacement during regular breathing."],
      rem: ["REM sleep", "rem_sleep", "Breathing varies more in REM; displacement and airflow need not change by equal amounts."],
      osa: ["Obstructive apnoea", "obstructive_apnoea", "During obstruction the airway is closed, but the chest and abdomen move in opposite directions as effort continues."],
      cheyne: ["Cheyne–Stokes", "cheyne_stokes", "A prescribed waxing and waning breathing pattern alternates with central pauses."]
    }},
    mri: { span: 30, states: {
      quiet: ["Quiet rest", "quiet_rest", "The AC belt follows changes in chest expansion. Breathing also shifts the magnetic field, and slower respiratory variation modulates BOLD."],
      sighs: ["Sighs & rail clipping", "quiet_rest", "Large breaths can exceed the belt's recording range. Terracotta bands mark clipped samples."],
      hold: ["6 s breath hold", "quiet_rest", "During a hold, the lung volume stays flat while the AC-coupled belt drifts back toward baseline."]
    }},
    bedside: { span: 16, states: {
      quiet: ["Quiet rest", "quiet_rest", "Capnography, arterial blood pressure, pulse oximetry and ECG show how each breath moves gas and blood pressure together."],
      narrowing: ["Airway narrowing", "moderate_bronchoconstriction", "The capnogram becomes sloped as the lung empties unevenly. Impedance follows chest displacement rather than airway flow."],
      sedation: ["Sedation / Opioid", "sedation_opioid", "Depressed respiratory drive slows breathing, raises arterial PaCO₂ and EtCO₂, and lowers oxygen saturation."]
    }},
    wearables: { span: 16, states: {
      young: ["Young adult rest", "quiet_rest", "Breathing modulates heart rate, ECG amplitude and the peripheral pulse. Neither waveform measures airflow directly."],
      ageing: ["Healthy ageing", "healthy_ageing", "A weaker respiratory heart-rate swing can make breathing harder to infer from a wearable even when air continues to move."],
      paced: ["Slow paced (0.1 Hz)", "paced_01hz", "Six breaths per minute and larger tidal volumes align respiration with slow cardiovascular oscillations and amplify RSA."]
    }},
    exercise: { span: 16, note: "Exercise scales metabolic CO₂ production alongside ventilation (isocapnic hyperpnoea); hyperventilation keeps resting metabolism so PaCO₂, EtCO₂ and BOLD fall.", states: {
      cpet: ["Exercise / CPET", "exercise_cpet", "High tidal volumes and fast rates push turbulent airway resistance up and drive large minute ventilation while EtCO₂ stays near baseline."],
      hypervent: ["Hyperventilation", "hyperventilation", "Ventilation above resting metabolic demand washes out arterial CO₂, lowering the capnogram plateau and cortical BOLD."]
    }}
  };
  var PHASE = {
    in: ["Breathing in", "The diaphragm contracts and air flows in."],
    out: ["Breathing out", "The diaphragm relaxes and the lungs spring back."],
    pause: ["Pause", "The lungs rest before the next breath."],
    occluded: ["Airway closed", "Effort continues against a collapsed airway."],
    closed: ["Breath held", "Airflow falls to zero."]
  };
  var st = { story: "pulmonary", state: "quiet", hidden: false, disp: "standard", ci: false };
  var stream, clock, lastTs, ranges = {}, phaseKey = "", lastLower = 0, lastDraw = 0, nextEvent = Infinity;
  function story() { return STORIES[st.story]; }
  function scenario() { return story().states[st.state]; }
  function montage() { return C.MONTAGES[st.story]; }
  function hiddenKeys() {
    if (st.story === "sleep" && st.state === "osa") return ["flow", "effort"];
    return montage().hidden;
  }
  function start() {
    var clipping = st.story === "mri" && st.state === "sighs";
    stream = new Live(C.liveParams(scenario()[1], { belt_clip_quantile: clipping ? 0.97 : null }));
    clock = 91;
    if (st.story === "mri" && (st.state === "hold" || clipping)) {
      stream.advanceTo(76);
      stream.trigger(clipping ? "sigh" : "hold");
    }
    stream.advanceTo(clock);
    lastTs = null; ranges = {}; phaseKey = ""; lastDraw = 0; nextEvent = clock + 15;
  }
  function select(id, state) {
    st.story = id; st.state = state || Object.keys(story().states)[0];
    syncUI(); start(); App.updateHash();
  }
  var LABELS = {
    flow: "Spirometry airflow", pressure: "Nasal cannula (pressure)", therm: "Thermistor",
    bands: "Chest & abdomen RIP", mri: "MRI B0 shift", volume: "True lung volume",
    effort: "Phrenic drive (P_mus)"
  };
  function plotName(k, hidden) {
    if (k === "flow" && hidden) return "True airflow";
    return LABELS[k] || window.PhrenicLabPlots.STRIPS[k].name;
  }
  function buildPlots(el, keys, hidden) {
    var LP = window.PhrenicLabPlots;
    el.innerHTML = keys.map(function (k) {
      var name = plotName(k, hidden), info = k === "capno" ? ' <span data-info="capno"></span>' : k === "effort" ? ' <span data-info="pmus"></span>' : "";
      return '<figure class="trace" data-signal="' + k + '"><figcaption class="t-' + LP.STRIPS[k].tone + '">' +
        name + info + ' <span class="unit">(' + LP.STRIPS[k].unit + ')</span></figcaption><canvas role="img" aria-label="' + name + '"></canvas></figure>';
    }).join("");
    App.info.enhance(el);
  }
  function setCallouts() {
    var airway = {id:"air", label:"Trachea", tone:"air", at:"trachea", side:"right", dy:-15},
      chest = {id:"chest", label:"Chest wall", tone:"belt", at:"chest", side:"left"},
      heart = {id:"heart", label:"Heart", tone:"heart", at:"heart", side:"right", dy:20},
      diaphragm = {id:"diaphragm", label:"Diaphragm", tone:"drive", at:"diaphragm", side:"right", dy:12},
      nerve = {id:"nerve", label:"Phrenic nerve", sub:"drive", tone:"drive", at:"phrenicR", side:"left", dy:-25},
      lungs = {id:"lung", label:"Lung", tone:"air", at:"bronchi_l", side:"right", dy:10},
      vagus = {id:"vagus", label:"Vagus nerve", tone:"heart", at:"vagusL", side:"left", dy:-22};
    var pins = {
      pulmonary: [airway, lungs, diaphragm],
      sleep: [airway, chest, diaphragm],
      mri: [chest, lungs, diaphragm],
      bedside: [airway, chest, heart],
      wearables: [heart, vagus, diaphragm],
      exercise: [airway, lungs, heart]
    }[st.story];
    if ((st.hidden && hiddenKeys().indexOf("effort") >= 0) || (st.story === "sleep" && st.state === "osa")) pins.push(nerve);
    App.stage.setCallouts(pins);
  }
  function syncUI() {
    $("exTitle").textContent = montage().label;
    $("exLede").textContent = scenario()[2];
    $("exModelNote").hidden = !story().note;
    $("exModelNote").textContent = story().note || "";
    $("exEvents").hidden = st.story !== "mri";
    $("exStates").innerHTML = Object.keys(story().states).map(function (k) {
      return '<button data-state="' + k + '" aria-pressed="' + (k === st.state) + '">' + story().states[k][0] + '</button>';
    }).join("");
    document.querySelectorAll("#exStories button").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.story === st.story)); });
    $("exHidden").hidden = !st.hidden;
    $("exReveal").setAttribute("aria-pressed", String(st.hidden));
    $("exReveal").innerHTML = '<span aria-hidden="true">' + (st.hidden ? '−' : '＋') + '</span> ' + (st.hidden ? "Hide underlying physiology" : "Reveal hidden physiology");
    if ($("exCi")) $("exCi").checked = st.ci;
    if ($("exCiLegend")) $("exCiLegend").hidden = !st.ci;
    document.querySelectorAll("#exDisp [data-disp]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.disp === st.disp)); });
    $("exRecorded").hidden = st.disp === "monitors";
    $("exMonitor").hidden = st.disp !== "monitors";
    buildPlots($("exRecorded"), montage().keys, false);
    buildPlots($("exHiddenPlots"), hiddenKeys(), true);
    if (App.stage.setSensors) App.stage.setSensors(montage().keys, { scene: st.story === "exercise" ? "pulmonary" : st.story, revealHidden: st.hidden });
    setCallouts();
  }
  function draw() {
    var LP = window.PhrenicLabPlots, span = story().span, win = stream.window(span, 0.02);
    if (st.disp === "monitors" && window.PhrenicMonitors) {
      window.PhrenicMonitors.drawExploreMonitor($("exMonitor"), st.story === "exercise" ? "pulmonary" : st.story, win, span, ranges);
    }
    document.querySelectorAll("#wsExplore figure[data-signal]").forEach(function (fig) {
      if (fig.closest("[hidden]")) return;
      var k = fig.dataset.signal, ser = LP.stripSeries(k, win).main;
      if (k === "therm") ser[0].color = "#568f88";
      var bands = LP.eventSpans(win, k === "belt");
      if (k === "belt" && win.rail !== null)
        ser.push({t:[0,span],y:[win.rail,win.rail], color:T.alt[0],dash:[5,4],width:1});
      var ribbons = null;
      if (st.ci && fig.closest("#exHidden") && window.PhrenicCI) {
        var pb = window.PhrenicCI.posteriorBand(k, win, montage().keys);
        if (pb) ribbons = [{ band: pb, color: ser[0].color }];
      }
      PL.chart(fig.querySelector("canvas"), {height: 128, span: span, series: ser,
        ribbons: ribbons, bands: bands, steady: [ranges, k + (ribbons ? "_ci" : "")], zero: k === "flow", xLabel: "Time (s)", labelOffset: win.labelOffset});
    });
  }
  function frame(ts) {
    if (!stream) return;
    clock += lastTs === null ? 0 : Math.min(0.1, (ts-lastTs)/1000); lastTs = ts;
    if (st.story === "mri" && st.state !== "quiet" && clock >= nextEvent) {
      stream.trigger(st.state === "hold" ? "hold" : "sigh");
      nextEvent = clock + (st.state === "hold" ? 22 : 18);
    }
    stream.advanceTo(clock);
    if (ts - lastDraw > 60) { draw(); lastDraw = ts; }
    var f = stream.anatomyFrame();
    if (f) {
      f.pmusPeak = stream.basePmax; App.stage.update(f);
      var key = A.phaseOf(f);
      if (key !== phaseKey) {
        phaseKey = key; var p = PHASE[key];
        $("exPhase").innerHTML = '<span class="phase-dot ph-' + key + '"></span><strong>' + p[0] + '.</strong> ' + p[1];
      }
    }
    if (ts - lastLower > 300) {
      lastLower = ts; var sm = stream.summary();
      $("exRateNum").textContent = fix(sm.rate, 1);
      $("exTptefNum").textContent = fix(sm.tptef, 2);
      $("exTrapNum").textContent = fix(Math.max(0, sm.vee), 2);
    }
  }
  $("exStories").innerHTML = Object.keys(STORIES).map(function (k) {
    return '<button data-story="' + k + '">' + C.MONTAGES[k].label + '</button>';
  }).join("");
  $("exStories").addEventListener("click", function (e) { var b = e.target.closest("[data-story]"); if (b) select(b.dataset.story); });
  $("exStates").addEventListener("click", function (e) { var b = e.target.closest("[data-state]"); if (b) select(st.story, b.dataset.state); });
  $("exReveal").addEventListener("click", function () { st.hidden = !st.hidden; syncUI(); draw(); App.updateHash(); });
  if ($("exCi")) $("exCi").addEventListener("change", function (e) { st.ci = e.target.checked; ranges = {}; syncUI(); draw(); App.updateHash(); });
  document.querySelectorAll("#exDisp [data-disp]").forEach(function (b) {
    b.addEventListener("click", function () { st.disp = b.dataset.disp; syncUI(); draw(); App.updateHash(); });
  });
  $("exSigh").addEventListener("click", function () { stream.trigger("sigh"); });
  $("exHold").addEventListener("click", function () { stream.trigger("hold"); });
  App.register("explore", {
    title: "Explore",
    activate: function (p) {
      var id = STORIES[p.story] ? p.story : st.story, state = STORIES[id].states[p.state] ? p.state : Object.keys(STORIES[id].states)[0];
      st.hidden = p.hidden === "1";
      st.ci = p.ci === "1";
      if (p.disp === "monitors" || p.disp === "standard") st.disp = p.disp;
      App.stage.defaultView();
      App.stage.setMode(p.anat === "3d" || p.anat === "diagram" || p.anat === "jar" ? p.anat : "subject");
      select(id, state); lastTs = null;
    },
    deactivate: function () {},
    frame: frame,
    resize: function () { ranges = {}; },
    hash: function () {
      var h = { story: st.story, state: st.state, hidden: st.hidden ? 1 : 0 };
      if (st.disp === "monitors") h.disp = "monitors";
      if (st.ci) h.ci = 1;
      return h;
    }
  });
})();
