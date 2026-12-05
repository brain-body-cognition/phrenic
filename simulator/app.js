/* Interface for the breathing simulator page. Engines: sim.js (port of phrenic) for the
   snapshot view and stream.js (the same equations run sample by sample) for the live view. */
(function () {
  "use strict";
  var S = window.BreathSim, Live = window.BreathLive;
  var INK = "#15212b", MUTED = "#5d605e", ACCENT = "#a63e2b", BLUE = "#205b90", LINE = "#d3d0c7", GRID = "#e6e1d5";
  var SANS = '"IBM Plex Sans", Helvetica, Arial, sans-serif';
  var AIRWAY = ["resistance_cmh2o_s_l", "rohrer_k2", "compliance_l_cmh2o", "exp_resistance_ratio",
    "volume_resistance_slope", "braking_tau_s", "ventilation_heterogeneity"];
  var PRESET_NARROWING = { quiet_rest: 0, seated_rest: 0, mild_bronchoconstriction: 0.5, moderate_bronchoconstriction: 1 };

  // Breathing presets: a phrenic lung preset plus page settings. Choosing one resets the
  // breathing and heart settings first, so presets don't inherit each other's values.
  var DEFAULT_BREATH = { rate_bpm: 14, vt_l: 0.5, rate_sd_bpm: 1, vt_cv: 0.08, duty_cycle: 0.4, effort_mode: "vt",
    heart_rate_bpm: 68, rsa_amp_bpm: 6, mayer_amp_bpm: 2.5, qrs_mod_depth: 0.2 };
  // phrenic presets, grouped for the menu.
  var BREATHING = [
    ["quiet_rest", "Lying at rest", "Rest and posture"],
    ["seated_rest", "Sitting at rest", "Rest and posture"],
    ["slow_deep", "Slow deep breathing", "Rest and posture"],
    ["fast_stressed", "Fast, stressed breathing", "Rest and posture"],
    ["healthy_ageing", "Older adult, weak heart-rate swing", "Rest and posture"],
    ["mild_bronchoconstriction", "Mild airway narrowing", "Airways and lungs"],
    ["moderate_bronchoconstriction", "Moderate airway narrowing", "Airways and lungs"],
    ["restrictive_stiff", "Stiff lungs (restrictive)", "Airways and lungs"],
    ["air_trapping", "Air trapping", "Airways and lungs"],
    ["nrem_sleep", "Non-REM sleep", "Sleep"],
    ["rem_sleep", "REM sleep", "Sleep"],
    ["cheyne_stokes", "Cheyne\u2013Stokes breathing", "Sleep"],
    ["obstructive_apnoea", "Obstructive sleep apnoea", "Sleep"]
  ];
  var LONG_PRESETS = { cheyne_stokes: true, obstructive_apnoea: true };
  // Recording problems: settings, the recordings that show the problem, and an event to add.
  var PROBLEMS = [
    ["clip", "Belt clipping on a sigh", { belt_clip: 0.97 }, ["flow", "bands", "belt"], "sigh"],
    ["hold", "Breath hold on every monitor", { hold_phase: "peak", hold_len: 6 }, ["flow", "bands", "belt", "capno", "imped", "ecg"], "hold"],
    ["loose", "Loose belt strap", {}, ["bands", "belt"], "loose"],
    ["aliasing", "Slow MRI sampling (TR 2 s, 22 breaths/min)", { rate_bpm: 22, mri_tr_s: 2.0, mri_shots_per_tr: 8 }, ["flow", "mri"], null],
    ["capdelay", "Capnograph sampling-line delay", { capno_delay_s: 3.0 }, ["flow", "capno"], null]
  ];
  function find(list, id) { for (var i = 0; i < list.length; i++) if (list[i][0] === id) return list[i]; return null; }

  function $(id) { return document.getElementById(id); }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function fix(x, d) { return Number(x).toFixed(d); }

  var state = Object.assign({
    view: "live", paused: false,
    mode: "simple", names: "plain", model: "mechanics", preset: "quiet_rest", activePreset: "quiet_rest", problem: "",
    asthma: false, narrowing: 0, narrowingPos: 0, effort_mode: "vt", peak_pmus_cmh2o: 6,
    duration_s: 30, fs: 100, seed: 1,
    rate_bpm: 14, rate_sd_bpm: 1, duty_cycle: 0.4, inh_pause_s: 0.15, exp_pause_s: 0.4, vt_l: 0.5, vt_cv: 0.08,
    sighs: [6.6], holds: [], swallows: [], looses: [], obstructions: [], tool: "sigh",
    sigh_scale: 2.2, hold_len: 6, hold_phase: "peak",
    ac_highpass_hz: 0.05, belt_clip: 1, noise_level: 0.01,
    capno_delay_s: 2.0, dead_space_l: 0.15, thermistor_tau_s: 0.70,
    speed: 1, span: 30, viewStart: 0,
    mri_tr_s: 1.5, mri_shots_per_tr: 8, mri_pe_scale_mm_per_l: 1.2, mri_polarity: 1,
    heart_rate_bpm: 68, rsa_amp_bpm: 6, mayer_amp_bpm: 2.5, qrs_mod_depth: 0.2,
    overlay: true,
    order: ["flow", "pressure", "therm", "bands", "bandsum", "belt", "ecg", "ppg", "capno", "imped", "effort", "megAp", "megPitch", "mri", "bold"],
    shown: { flow: true, pressure: true, therm: false, bands: true, bandsum: false, belt: true, ecg: true, ppg: true, capno: false, imped: false,
      effort: false, megAp: false, megPitch: false, mri: false, bold: false }
  }, S.PRESETS.quiet_rest);

  // The live view always runs the lung model; the simple waveform exists only as a snapshot.
  function live() { return state.view === "live"; }
  function isRec() { return state.view === "reconstruct"; }
  function mech() { return live() || state.model === "mechanics"; }

  // ------------------------------------------------------------------
  // Control definitions. Every control edits the one shared state.
  // ------------------------------------------------------------------
  var GROUPS = [
    { id: "breathing", title: "Breathing", open: true },
    { id: "asthma", title: "Asthma", open: true },
    { id: "recording", title: "Recording problems", open: true },
    { id: "effort", title: "Breath timing and effort" },
    { id: "lungs", title: "Airways and lungs" },
    { id: "chest", title: "Chest and abdomen" },
    { id: "variability", title: "Variation between breaths" },
    { id: "events", title: "Sighs, holds and swallows" },
    { id: "heart", title: "Heart" },
    { id: "sleep", title: "Sleep patterns" },
    { id: "gas", title: "Capnograph and thermistor" },
    { id: "mri", title: "MRI" },
    { id: "run", title: "Model and snapshot length" }
  ];

  function lagText(v) { return fix(v, 2) + " s" + (v < 0 ? ", abdomen first" : v > 0 ? ", chest first" : ""); }
  function ratioText(v) { return "\u00d7" + fix(v, 2); }
  function asthmaDetail() { return mech() && state.asthma && state.mode === "simple"; }

  var CONTROLS = [
    { k: "rate_bpm", g: "breathing", simple: true, label: "Breathing rate", min: 6, max: 30, step: 0.5, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "vt_l", g: "breathing", simple: true, label: "Breath depth (tidal volume)", min: 0.2, max: 1.2, step: 0.01, fmt: function (v) { return fix(v, 2) + " L"; },
      show: function () { return !mech() || state.effort_mode === "vt"; } },
    { k: "peak_pmus_cmh2o", g: "breathing", simple: true, label: "Peak breathing muscle effort", min: 1, max: 30, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O"; },
      show: function () { return mech() && state.effort_mode === "pmus"; } },
    { k: "resistance_cmh2o_s_l", g: "breathing", simple: true, mechOnly: true, airway: true, label: "Airway resistance", min: 1, max: 20, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O\u00b7s/L"; } },
    { k: "rc_ab_lag_s", g: "breathing", simple: true, label: "Chest\u2013abdomen timing", min: -0.5, max: 0.5, step: 0.01, fmt: lagText },

    { k: "asthma", g: "asthma", simple: true, mechOnly: true, kind: "check", label: "Narrowed airways, as in asthma", plainOnly: true,
      tip: "Narrowed airways resist flow, most of all when breathing out. Breathing out slows, expiratory flow peaks earlier and air is left in the lungs at the end of each breath." },
    { k: "narrowing", g: "asthma", simple: true, mechOnly: true, kind: "narrowing", label: "How narrow the airways are", min: 0, max: 1, step: 0.01,
      plainOnly: true, tip: "Halfway matches the mild preset; the far end matches the moderate preset.", show: function () { return state.asthma; } },
    { k: "exp_resistance_ratio", g: "asthma", simple: true, mechOnly: true, airway: true, label: "Extra resistance when breathing out", min: 1, max: 2.5, step: 0.05, fmt: ratioText, show: asthmaDetail },
    { k: "volume_resistance_slope", g: "asthma", simple: true, mechOnly: true, airway: true, label: "Narrowing late in breathing out", min: 0, max: 4, step: 0.05, fmt: function (v) { return fix(v, 2); }, show: asthmaDetail },
    { k: "ventilation_heterogeneity", g: "asthma", simple: true, mechOnly: true, airway: true, label: "Uneven narrowing between lung regions", min: 0, max: 0.9, step: 0.01, fmt: function (v) { return fix(v, 2); },
      tip: "Two lung regions, one narrowed more than the other. The narrowed region empties last, which tilts the top of each capnogram breath upwards (the shark-fin shape).", show: asthmaDetail },
    { k: "compliance_l_cmh2o", g: "asthma", simple: true, mechOnly: true, airway: true, label: "Lung and chest stretchiness (compliance)", min: 0.03, max: 0.2, step: 0.002, fmt: function (v) { return fix(v, 3) + " L/cmH\u2082O"; }, show: asthmaDetail },

    { k: "belt_clip", g: "recording", simple: true, label: "Belt clipping level", min: 0.8, max: 1, step: 0.01, param: "belt_clip_quantile",
      fmt: function (v) { return v >= 0.999 ? "off" : "top " + Math.round((1 - v) * 100) + "% clipped"; } },
    { k: "ac_highpass_hz", g: "recording", simple: true, label: "Belt drift back to baseline", min: 0, max: 0.3, step: 0.005, fmt: function (v) { return v === 0 ? "off" : fix(v, 3) + " Hz"; } },
    { k: "noise_level", g: "recording", label: "Sensor noise", min: 0, max: 0.05, step: 0.001, fmt: function (v) { return fix(v, 3); } },
    { k: "fs", g: "recording", label: "Sampling rate", min: 50, max: 200, step: 10, fmt: function (v) { return v + " Hz"; } },

    { k: "effort_mode", g: "effort", mechOnly: true, kind: "radio", label: "Breath size is set by", param: "vt_l or peak_pmus_cmh2o",
      options: [["vt", "target depth"], ["pmus", "muscle effort"]] },
    { k: "duty_cycle", g: "effort", label: "Share of each breath spent breathing in", min: 0.25, max: 0.6, step: 0.01, fmt: function (v) { return fix(v, 2); } },
    { k: "braking_tau_s", g: "effort", mechOnly: true, airway: true, label: "Muscle relaxation after breathing in", min: 0, max: 0.8, step: 0.01, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "inh_pause_s", g: "effort", label: "Pause after breathing in", min: 0, max: 1, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; }, show: function () { return !mech(); } },
    { k: "exp_pause_s", g: "effort", label: "Pause after breathing out", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; }, show: function () { return !mech(); } },

    { k: "ventilation_heterogeneity", g: "lungs", mechOnly: true, airway: true, label: "Uneven narrowing between lung regions", min: 0, max: 0.9, step: 0.01, fmt: function (v) { return fix(v, 2); },
      tip: "Two lung regions, one narrowed more than the other. The narrowed region empties last, which tilts the top of each capnogram breath upwards (the shark-fin shape)." },
    { k: "rohrer_k2", g: "lungs", mechOnly: true, airway: true, label: "Extra resistance at high flow", min: 0, max: 6, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O\u00b7s\u00b2/L\u00b2"; } },
    { k: "compliance_l_cmh2o", g: "lungs", mechOnly: true, airway: true, label: "Lung and chest stretchiness (compliance)", min: 0.03, max: 0.2, step: 0.002, fmt: function (v) { return fix(v, 3) + " L/cmH\u2082O"; } },
    { k: "exp_resistance_ratio", g: "lungs", mechOnly: true, airway: true, label: "Extra resistance when breathing out", min: 1, max: 2.5, step: 0.05, fmt: function (v) { return "\u00d7" + fix(v, 2); } },
    { k: "volume_resistance_slope", g: "lungs", mechOnly: true, airway: true, label: "Narrowing late in breathing out", min: 0, max: 4, step: 0.05, fmt: function (v) { return fix(v, 2); } },

    { k: "rc_fraction", g: "chest", label: "Chest share of each breath", min: 0.2, max: 0.8, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },

    { k: "rate_sd_bpm", g: "variability", label: "Variation in rate", min: 0, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " /min"; } },
    { k: "vt_cv", g: "variability", label: "Variation in depth", min: 0, max: 0.3, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "ar1_phi", g: "variability", mechOnly: true, label: "Similarity of neighbouring breaths", min: 0, max: 0.9, step: 0.01, fmt: function (v) { return fix(v, 2); } },
    { k: "drift_amp_frac", g: "variability", mechOnly: true, label: "Slow drift over a minute or so", min: 0, max: 0.2, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "seed", g: "variability", kind: "button", label: "New random breaths", param: "seed" },

    { k: "sigh_scale", g: "events", label: "Sigh depth", min: 1, max: 3.5, step: 0.05, fmt: function (v) { return "\u00d7" + fix(v, 2); } },
    { k: "post_sigh_pause_s", g: "events", mechOnly: true, label: "Extra pause after a sigh", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "post_sigh_scale", g: "events", mechOnly: true, label: "Depth of the breath after a sigh", min: 0.5, max: 1, step: 0.01, fmt: function (v) { return "\u00d7" + fix(v, 2); } },
    { k: "hold_len", g: "events", label: "Breath hold length", min: 2, max: 10, step: 0.5, param: "hold_intervals_s",
      fmt: function (v) { return fix(v, 1) + " s"; } },
    { k: "hold_phase", g: "events", kind: "radio", label: "Hold the breath", options: [["peak", "after breathing in"], ["trough", "after breathing out"]] },

    { k: "heart_rate_bpm", g: "heart", label: "Heart rate", min: 45, max: 110, step: 1, fmt: function (v) { return v + " /min"; } },
    { k: "rsa_amp_bpm", g: "heart", label: "Heart rate swing with each breath", min: 0, max: 15, step: 0.5, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "mayer_amp_bpm", g: "heart", label: "Slow blood pressure waves (about 10 s)", min: 0, max: 6, step: 0.1, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "qrs_mod_depth", g: "heart", label: "Change in ECG beat height with breathing", min: 0, max: 0.5, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },

    { k: "periodic_cycle_s", g: "sleep", mechOnly: true, label: "Cheyne–Stokes cycle length", min: 0, max: 90, step: 1,
      fmt: function (v) { return v === 0 ? "off" : v + " s"; }, tip: "Breathing waxes and wanes over this cycle, with a pause in each. A prescribed pattern, not a model of blood-gas control." },
    { k: "periodic_apnoea_frac", g: "sleep", mechOnly: true, label: "Share of each cycle without breathing", min: 0, max: 0.85, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "obstructive_period_s", g: "sleep", mechOnly: true, label: "Time between obstructive apnoeas", min: 0, max: 120, step: 1,
      fmt: function (v) { return v === 0 ? "off" : v + " s"; }, tip: "The airway closes while breathing efforts continue: no airflow, chest and abdomen move in opposite directions, efforts grow, then two recovery breaths." },
    { k: "obstructive_duration_s", g: "sleep", mechOnly: true, label: "Obstructive apnoea length", min: 4, max: 30, step: 1, fmt: function (v) { return v + " s"; } },
    { k: "capno_delay_s", g: "gas", label: "Capnograph sampling delay", min: 0, max: 5, step: 0.1, fmt: function (v) { return fix(v, 1) + " s"; },
      tip: "Time for gas to travel down a sidestream sampling line; 0 for a mainstream sensor at the mouth." },
    { k: "dead_space_l", g: "gas", label: "Airway dead space", min: 0.05, max: 0.3, step: 0.005, fmt: function (v) { return fix(v, 3) + " L"; } },
    { k: "thermistor_tau_s", g: "gas", label: "Thermistor response time", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "mri_tr_s", g: "mri", label: "Time per brain volume (TR)", min: 0.5, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "mri_shots_per_tr", g: "mri", label: "Samples within each volume", min: 1, max: 16, step: 1, fmt: function (v) { return String(v); } },
    { k: "mri_pe_scale_mm_per_l", g: "mri", label: "Head shift per litre of air", min: 0.2, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " mm/L"; } },
    { k: "mri_polarity", g: "mri", kind: "radio", label: "Sign of the shift", options: [[1, "positive"], [-1, "negative"]] },

    { k: "model", g: "run", kind: "radio", label: "Breathing engine", options: [["mechanics", "lung model"], ["analytic", "simple waveform"]], show: function () { return !live(); } },
    { k: "duration_s", g: "run", label: "Snapshot length", min: 15, max: 90, step: 5, fmt: function (v) { return v + " s"; }, show: function () { return !live(); } }
  ];

  // ------------------------------------------------------------------
  // State changes
  // ------------------------------------------------------------------
  function applyNarrowing(n) {
    var q = S.PRESETS.quiet_rest, m = S.PRESETS.mild_bronchoconstriction, o = S.PRESETS.moderate_bronchoconstriction;
    var a = n <= 0.5 ? q : m, b = n <= 0.5 ? m : o, f = n <= 0.5 ? n / 0.5 : (n - 0.5) / 0.5;
    AIRWAY.forEach(function (k) { state[k] = +(a[k] + (b[k] - a[k]) * f).toFixed(4); });
  }

  function setValue(c, v) {
    if (c.k === "asthma") {
      var n = v ? (state.narrowing > 0 ? state.narrowing : 0.5) : 0;
      state.asthma = v; state.narrowing = n; state.narrowingPos = n; applyNarrowing(n); state.activePreset = null;
    } else if (c.kind === "narrowing") {
      state.narrowing = v; state.narrowingPos = v; applyNarrowing(v); state.activePreset = null;
    } else {
      state[c.k] = v;
      if (c.airway) state.narrowing = null;
      if (S.MECH_KEYS.indexOf(c.k) >= 0 || DEFAULT_BREATH[c.k] !== undefined) state.activePreset = null;
    }
    if (c.k === "effort_mode" && v === "pmus" && lastSim && lastSim.basePmax) state.peak_pmus_cmh2o = +lastSim.basePmax.toFixed(1);
    if (c.k === "model") renderStripList();
  }

  function choosePreset(id) {
    state.model = "mechanics"; state.preset = id; state.activePreset = id;
    Object.assign(state, DEFAULT_BREATH, S.PRESETS[id], S.SHARED_DEFAULTS[id] || {});
    var nar = PRESET_NARROWING[id];
    state.narrowing = nar === undefined ? 0 : nar; state.narrowingPos = state.narrowing;
    state.asthma = state.narrowing > 0;
    // The sleep patterns repeat every 40-50 s, so show a longer stretch.
    if (LONG_PRESETS[id]) { state.duration_s = Math.max(state.duration_s, 90); state.span = 90; liveRanges = {}; }
    renderControls(); renderStripList(); syncZoom(); schedule();
  }

  // Settings the recording problems change, restored before the next problem is applied.
  var PROBLEM_DEFAULTS = { belt_clip: 1, capno_delay_s: 2.0, mri_tr_s: 1.5, mri_shots_per_tr: 8 };
  function chooseProblem(id) {
    var prev = find(PROBLEMS, state.problem), pr = find(PROBLEMS, id);
    state.problem = id;
    Object.assign(state, PROBLEM_DEFAULTS);
    if (prev && prev[2].rate_bpm !== undefined && state.rateBeforeProblem !== undefined) {
      state.rate_bpm = state.rateBeforeProblem;
      if (state.presetBeforeProblem) state.activePreset = state.presetBeforeProblem;
    }
    if (!pr) { renderControls(); schedule(); return; }
    if (pr[2].rate_bpm !== undefined) { state.rateBeforeProblem = state.rate_bpm; state.presetBeforeProblem = state.activePreset; state.activePreset = null; }
    Object.assign(state, pr[2]);
    state.overlay = true;
    state.order.forEach(function (k) { state.shown[k] = pr[3].indexOf(k) >= 0; });
    state.order = pr[3].concat(state.order.filter(function (k) { return pr[3].indexOf(k) < 0; }));
    var d = state.duration_s;
    if (pr[4] && live()) { applyLiveSettings(); if (stream) stream.trigger(pr[4]); }
    else if (pr[4]) {
      state.sighs = []; state.holds = []; state.swallows = []; state.looses = [];
      if (pr[4] === "sigh") state.sighs = [r1(0.45 * d)];
      if (pr[4] === "hold") state.holds = [[r1(0.35 * d), Math.min(state.hold_len, r1(0.4 * d))]];
      if (pr[4] === "loose") state.looses = [[r1(0.5 * d), 3]];
    }
    renderControls(); renderStripList(); schedule();
  }

  // ------------------------------------------------------------------
  // Controls
  // ------------------------------------------------------------------
  var openGroups = {};
  GROUPS.forEach(function (g) { openGroups[g.id] = !!g.open; });
  var controlEls = [];

  function makeControl(c) {
    var div = document.createElement("div");
    div.className = "ctrl";
    // One name per control: the plain label or the phrenic parameter, with the other on hover.
    var paramText = c.param || c.k, code = state.names === "code" && !c.plainOnly;
    var name = code ? '<span class="pname">' + paramText + '</span>' : c.label;
    var tipText = c.plainOnly ? c.tip : (code ? c.label : paramText) + (c.tip ? ". " + c.tip : "");
    var tip = ' title="' + tipText + '"';
    if (c.kind === "check") {
      div.innerHTML = '<label' + tip + '><input type="checkbox"> ' + name + '</label>';
      var cb = div.querySelector("input");
      cb.addEventListener("change", function () { setValue(c, cb.checked); refresh(); });
      controlEls.push({ c: c, div: div, input: cb });
    } else if (c.kind === "radio") {
      var name = "r_" + c.k, opts = c.options.map(function (o) {
        return '<label><input type="radio" name="' + name + '" value="' + o[0] + '"> ' + o[1] + '</label>';
      }).join("");
      div.innerHTML = '<div class="row"><span' + tip + '>' + name + '</span></div><div class="opts">' + opts + '</div>';
      var radios = div.querySelectorAll("input");
      radios.forEach(function (r) {
        r.addEventListener("change", function () {
          var v = typeof c.options[0][0] === "number" ? Number(r.value) : r.value;
          setValue(c, v); refresh();
        });
      });
      controlEls.push({ c: c, div: div, radios: radios });
    } else if (c.kind === "button") {
      div.innerHTML = '<button type="button" class="box"' + tip + '>' + c.label + '</button> <span class="small"></span>';
      var btn = div.querySelector("button");
      btn.addEventListener("click", function () { state.seed = state.seed % 9999 + 1; refresh(); });
      controlEls.push({ c: c, div: div, button: btn, span: div.querySelector("span") });
    } else {
      var id = "c_" + c.k;
      div.innerHTML = '<label class="row" for="' + id + '"' + tip + '><span>' + name + '</span><span class="val"></span></label>' +
        '<input type="range" id="' + id + '" min="' + c.min + '" max="' + c.max + '" step="' + c.step + '">';
      var input = div.querySelector("input");
      input.addEventListener("input", function () { setValue(c, Number(input.value)); refresh(); });
      controlEls.push({ c: c, div: div, input: input, val: div.querySelector(".val") });
    }
    return div;
  }

  function renderControls() {
    var box = $("controlGroups");
    box.innerHTML = "";
    controlEls = [];
    GROUPS.forEach(function (g) {
      var items = CONTROLS.filter(function (c) { return c.g === g.id && (state.mode === "advanced" || c.simple); });
      if (!items.length) return;
      var wrap = document.createElement("details");
      wrap.open = openGroups[g.id];
      wrap.innerHTML = "<summary>" + g.title + "</summary>";
      wrap.addEventListener("toggle", function () { openGroups[g.id] = wrap.open; });
      wrap.className = "group";
      wrap.dataset.group = g.id;
      if (g.id === "asthma") {
        var note = document.createElement("p");
        note.className = "note";
        note.id = "asthmaNote";
        wrap.appendChild(note);
      }
      items.forEach(function (c) { wrap.appendChild(makeControl(c)); });
      box.appendChild(wrap);
    });
    document.querySelectorAll("[data-mode]").forEach(function (b) { b.classList.toggle("active", b.dataset.mode === state.mode); });
    document.querySelectorAll("[data-names]").forEach(function (b) { b.classList.toggle("active", b.dataset.names === state.names); });
    syncControls();
  }

  function syncControls() {
    controlEls.forEach(function (e) {
      var c = e.c, visible = (!c.show || c.show()) && !(c.mechOnly && !mech());
      e.div.style.display = visible ? "" : "none";
      if (e.input && e.input.type === "checkbox") e.input.checked = !!state[c.k];
      else if (e.radios) e.radios.forEach(function (r) { r.checked = String(state[c.k]) === r.value; });
      else if (e.button) e.span.textContent = "";
      else if (c.kind === "narrowing") {
        e.input.value = state.narrowingPos;
        var n = state.narrowing;
        e.val.textContent = n === null ? "custom" : n === 0 ? "none" : n === 0.5 ? "mild" : n === 1 ? "moderate" : Math.round(n * 100) + "%";
      } else {
        e.input.value = state[c.k];
        e.val.textContent = c.fmt ? c.fmt(state[c.k]) : state[c.k];
      }
    });
    var note = $("asthmaNote");
    if (note) {
      note.textContent = mech() ? "" : "Needs the lung model (Advanced, Model and length).";
      note.style.display = mech() ? "none" : "";
    }
    $("breathingSel").value = state.activePreset && mech() ? state.activePreset : "custom";
    $("problemSel").value = state.problem;
    syncEvents();
    $("overlay").checked = state.overlay;
  }

  function refresh() { syncControls(); schedule(); }

  // ------------------------------------------------------------------
  // View switch and event controls. In the snapshot each event sits at a fixed time;
  // in the live view the buttons add the event to the next breath.
  // ------------------------------------------------------------------
  function holdText() { return fix(state.hold_len, state.hold_len % 1 ? 1 : 0) + " s breath hold"; }

  var TOOLS = [["sigh", "Sigh"], ["hold", "Breath hold"], ["swallow", "Swallow"], ["obstruct", "Obstructive apnoea"], ["loose", "Loose strap"]];

  function renderEvents() {
    var box = $("events");
    if (live()) {
      box.innerHTML = '<span class="lbl">Add now:</span>' +
        '<button type="button" class="box" data-ev="sigh">Sigh</button>' +
        '<button type="button" class="box" data-ev="hold" id="evHoldBtn"></button>' +
        '<button type="button" class="box" data-ev="swallow">Swallow</button>' +
        '<button type="button" class="box" data-ev="obstruct">Obstructive apnoea</button>' +
        '<button type="button" class="box" data-ev="loose">Loose strap</button>';
      box.querySelectorAll("[data-ev]").forEach(function (b) {
        b.addEventListener("click", function () { if (stream) { stream.trigger(b.dataset.ev); if (state.paused) togglePause(); } });
      });
    } else {
      box.innerHTML = '<span class="lbl" title="Click the recordings to place this event at that time. Click an event to remove it.">Click to add:</span>' +
        TOOLS.map(function (t) { return '<button type="button" class="linkbtn" data-tool="' + t[0] + '">' + t[1] + '</button>'; }).join('<span class="sep">&middot;</span>') +
        '<button type="button" class="linkbtn" id="evClear" style="margin-left:18px">Clear all</button>';
      box.querySelectorAll("[data-tool]").forEach(function (b) {
        b.addEventListener("click", function () { state.tool = b.dataset.tool; syncEvents(); });
      });
      $("evClear").addEventListener("click", function () { state.sighs = []; state.holds = []; state.swallows = []; state.looses = []; state.obstructions = []; schedule(); });
    }
    document.querySelectorAll("[data-view]").forEach(function (b) { b.classList.toggle("active", b.dataset.view === state.view); });
    $("pause").style.display = live() ? "" : "none";
    $("speedBox").style.display = live() ? "" : "none";
    $("strips").style.cursor = live() ? "default" : "crosshair";
    syncEvents();
  }

  function syncEvents() {
    if (live()) {
      var hb = $("evHoldBtn");
      if (hb) hb.textContent = holdText();
      $("pause").textContent = state.paused ? "Resume" : "Pause";
      document.querySelectorAll("[data-speed]").forEach(function (b) { b.classList.toggle("active", Number(b.dataset.speed) === state.speed); });
      return;
    }
    if (!mech() && (state.tool === "swallow" || state.tool === "obstruct")) state.tool = "sigh";
    document.querySelectorAll("[data-tool]").forEach(function (b) {
      b.classList.toggle("active", b.dataset.tool === state.tool);
      b.disabled = (b.dataset.tool === "swallow" || b.dataset.tool === "obstruct") && !mech();
      if (b.dataset.tool === "hold") b.textContent = holdText();
    });
  }

  // Snapshot: place the chosen event at time t, or remove an event already there.
  function placeEvent(t) {
    t = Math.round(t * 10) / 10;
    var saved = JSON.stringify([state.sighs, state.holds, state.swallows, state.looses, state.obstructions]), d = state.duration_s, removed = false;
    function drop(list, hit) { for (var i = 0; i < list.length; i++) if (hit(list[i])) { list.splice(i, 1); removed = true; return; } }
    drop(state.holds, function (h) { return t >= h[0] - 0.3 && t <= h[0] + h[1] + 0.3; });
    if (!removed) drop(state.obstructions, function (h) { return t >= h[0] - 0.3 && t <= h[0] + h[1] + 0.3; });
    if (!removed) drop(state.looses, function (h) { return t >= h[0] - 0.3 && t <= h[0] + h[1] + 0.3; });
    if (!removed) drop(state.sighs, function (x) { return t >= x - 1 && t <= x + 4; });
    if (!removed) drop(state.swallows, function (x) { return Math.abs(t - x) <= 0.8; });
    if (!removed) {
      if (state.tool === "sigh") state.sighs.push(t);
      else if (state.tool === "swallow") state.swallows.push(t);
      else if (state.tool === "hold") state.holds.push([t, Math.min(state.hold_len, r1(d - t - 0.5))]);
      else if (state.tool === "obstruct") state.obstructions.push([t, Math.min(state.obstructive_duration_s, r1(d - t - 0.5))]);
      else state.looses.push([t, Math.min(3, r1(d - t))]);
    }
    try { S.simulate(simParams()); }
    catch (err) {
      var back = JSON.parse(saved);
      state.sighs = back[0]; state.holds = back[1]; state.swallows = back[2]; state.looses = back[3]; state.obstructions = back[4];
      $("status").textContent = "That event doesn\u2019t fit there: " + err.message + ".";
      return;
    }
    render();
  }

  function syncViewShell() {
    var rec = isRec();
    document.querySelectorAll("[data-view]").forEach(function (b) { b.classList.toggle("active", b.dataset.view === state.view); });
    $("forwardSidebar").hidden = rec;
    $("reconstructSidebar").hidden = !rec;
    $("forwardHead").hidden = rec;
    $("workspace").hidden = rec;
    $("reconstructPanel").hidden = !rec;
    $("presets").style.display = rec ? "none" : "";
    $("events").style.display = rec ? "none" : "";
    $("pause").style.display = live() ? "" : "none";
    $("speedBox").style.display = live() ? "" : "none";
  }

  function setView(v) {
    if (v === state.view) return;
    state.view = v;
    liveRanges = {};
    if (live()) startLive(); else stopLive();
    syncViewShell();
    if (isRec()) {
      if (window.ReconstructView) window.ReconstructView.activate();
      return;
    }
    renderEvents(); renderControls(); renderStripList(); syncZoom(); schedule();
  }

  function togglePause() {
    state.paused = !state.paused;
    lastTs = null;
    syncEvents();
  }

  // ------------------------------------------------------------------
  // Recordings list
  // ------------------------------------------------------------------
  var STRIPS = {
    flow: { name: "Airflow", unit: "L/s" },
    pressure: { name: "Nasal pressure", unit: "a.u." },
    therm: { name: "Nasal thermistor", unit: "a.u." },
    bands: { name: "Chest and abdomen bands", unit: "L; chest dark, abdomen blue" },
    bandsum: { name: "Sum of both bands", unit: "L" },
    belt: { name: "Pneumatic belt", unit: "a.u." },
    ecg: { name: "ECG", unit: "mV" },
    ppg: { name: "Finger pulse (PPG)", unit: "a.u." },
    capno: { name: "Capnograph", unit: "CO\u2082, mmHg" },
    imped: { name: "Thoracic impedance", unit: "\u03a9" },
    effort: { name: "Breathing muscle effort", unit: "cmH\u2082O" },
    megAp: { name: "MEG head position", unit: "front\u2013back, mm" },
    megPitch: { name: "MEG head pitch", unit: "degrees" },
    mri: { name: "MRI head shift", unit: "mm; line within volumes, dots per volume" },
    bold: { name: "BOLD CO\u2082 wave", unit: "%, once per volume" }
  };
  function available(k) { return k !== "effort" || mech(); }

  function renderStripList() {
    var ul = $("stripList");
    ul.innerHTML = "";
    state.order.forEach(function (k, i) {
      var li = document.createElement("li");
      if (!available(k)) li.className = "na";
      li.innerHTML = '<label><input type="checkbox"> ' + STRIPS[k].name + (available(k) ? "" : " (lung model only)") + '</label>' +
        '<button type="button" aria-label="Move ' + STRIPS[k].name + ' up">\u2191</button>' +
        '<button type="button" aria-label="Move ' + STRIPS[k].name + ' down">\u2193</button>';
      var cb = li.querySelector("input"), up = li.querySelectorAll("button")[0], down = li.querySelectorAll("button")[1];
      cb.checked = !!state.shown[k];
      cb.disabled = !available(k);
      up.disabled = i === 0;
      down.disabled = i === state.order.length - 1;
      cb.addEventListener("change", function () { state.shown[k] = cb.checked; schedule(); });
      up.addEventListener("click", function () { move(i, -1); });
      down.addEventListener("click", function () { move(i, 1); });
      ul.appendChild(li);
    });
  }
  function move(i, d) {
    var j = i + d, o = state.order;
    if (j < 0 || j >= o.length) return;
    var t = o[i]; o[i] = o[j]; o[j] = t;
    renderStripList();
    var btn = $("stripList").children[j].querySelectorAll("button")[d < 0 ? 0 : 1];
    if (!btn.disabled) btn.focus();
    schedule();
  }

  // ------------------------------------------------------------------
  // Simulation parameters, event placement and the Python call
  // ------------------------------------------------------------------
  function r1(x) { return Math.round(x * 10) / 10; }

  // Snapshot events that fit inside the current run length.
  function fittedEvents() {
    var d = state.duration_s;
    function byTime(a, b) { return (a[0] === undefined ? a : a[0]) - (b[0] === undefined ? b : b[0]); }
    return {
      sighs: state.sighs.filter(function (t) { return t < d; }).sort(byTime),
      swallows: state.swallows.filter(function (t) { return t < d; }).sort(byTime),
      obstructions: state.obstructions.filter(function (h) { return h[0] < d - 1; }).map(function (h) { return [h[0], Math.min(h[1], r1(d - h[0] - 0.5))]; }).sort(byTime),
      holds: state.holds.filter(function (h) { return h[0] < d - 1; }).map(function (h) { return [h[0], Math.min(h[1], r1(d - h[0] - 0.5))]; }).sort(byTime),
      looses: state.looses.filter(function (h) { return h[0] < d - 0.2; }).map(function (h) { return [h[0], Math.min(h[1], r1(d - h[0]))]; }).sort(byTime)
    };
  }

  // Settings for the live engine: the lung model with every current setting, and no
  // scheduled events (those are added with the buttons).
  function liveParams() {
    var s = state, p = {
      model: "mechanics", preset: s.preset || "quiet_rest", fs: s.fs, seed: s.seed,
      rate_bpm: s.rate_bpm, rate_sd_bpm: s.rate_sd_bpm, duty_cycle: s.duty_cycle, vt_l: s.vt_l, vt_cv: s.vt_cv,
      sigh_scale: s.sigh_scale, hold_len: s.hold_len, hold_phase: s.hold_phase,
      ac_highpass_hz: s.ac_highpass_hz, belt_clip_quantile: s.belt_clip >= 0.999 ? null : s.belt_clip,
      mri_tr_s: s.mri_tr_s, mri_shots_per_tr: s.mri_shots_per_tr, mri_pe_scale_mm_per_l: s.mri_pe_scale_mm_per_l,
      mri_polarity: s.mri_polarity, heart_rate_bpm: s.heart_rate_bpm, rsa_amp_bpm: s.rsa_amp_bpm,
      mayer_amp_bpm: s.mayer_amp_bpm, qrs_mod_depth: s.qrs_mod_depth, noise_level: s.noise_level,
      capno_delay_s: s.capno_delay_s, dead_space_l: s.dead_space_l, thermistor_tau_s: s.thermistor_tau_s,
      peak_pmus_cmh2o: s.effort_mode === "pmus" ? s.peak_pmus_cmh2o : null
    };
    S.MECH_KEYS.forEach(function (k) { p[k] = s[k]; });
    return p;
  }

  function simParams() {
    var s = state, ev = fittedEvents(), p = {
      model: s.model, duration_s: s.duration_s, fs: s.fs, seed: s.seed,
      rate_bpm: s.rate_bpm, rate_sd_bpm: s.rate_sd_bpm, duty_cycle: s.duty_cycle, vt_l: s.vt_l, vt_cv: s.vt_cv,
      sigh_times_s: ev.sighs, sigh_scale: s.sigh_scale,
      hold_intervals_s: ev.holds, hold_phase: s.hold_phase,
      ac_highpass_hz: s.ac_highpass_hz, belt_clip_quantile: s.belt_clip >= 0.999 ? null : s.belt_clip,
      loose_intervals_s: ev.looses,
      mri_tr_s: s.mri_tr_s, mri_shots_per_tr: s.mri_shots_per_tr, mri_pe_scale_mm_per_l: s.mri_pe_scale_mm_per_l,
      mri_polarity: s.mri_polarity, ecg_fs: 500, heart_rate_bpm: s.heart_rate_bpm, rsa_amp_bpm: s.rsa_amp_bpm,
      mayer_amp_bpm: s.mayer_amp_bpm, qrs_mod_depth: s.qrs_mod_depth, noise_level: s.noise_level,
      rc_fraction: s.rc_fraction, rc_ab_lag_s: s.rc_ab_lag_s,
      capno_delay_s: s.capno_delay_s, dead_space_l: s.dead_space_l, thermistor_tau_s: s.thermistor_tau_s
    };
    if (mech()) {
      p.preset = s.preset;
      S.MECH_KEYS.forEach(function (k) { p[k] = s[k]; });
      p.peak_pmus_cmh2o = s.effort_mode === "pmus" ? s.peak_pmus_cmh2o : null;
      p.swallow_times_s = ev.swallows;
      p.obstructive_intervals_s = ev.obstructions;
    } else {
      p.inh_pause_s = s.inh_pause_s; p.exp_pause_s = s.exp_pause_s; p.swallow_times_s = [];
    }
    return p;
  }

  function pyNum(v) { return String(+(+v).toFixed(4)); }
  function pyVal(v) {
    if (v === null) return "None";
    if (typeof v === "string") return '"' + v + '"';
    if (Array.isArray(v)) {
      if (!v.length) return "()";
      var inner = v.map(pyVal).join(", ");
      return "(" + inner + (v.length === 1 ? ",)" : ")");
    }
    return pyNum(v);
  }
  function pythonCall() {
    var p = simParams(), keys = ["model"];
    if (mech()) keys.push("preset");
    keys = keys.concat(["duration_s", "fs", "seed", "rate_bpm", "rate_sd_bpm", "duty_cycle"]);
    if (mech()) {
      keys.push(p.peak_pmus_cmh2o === null ? "vt_l" : "peak_pmus_cmh2o");
      keys = keys.concat(S.MECH_KEYS);
    } else keys = keys.concat(["vt_l", "inh_pause_s", "exp_pause_s"]);
    keys = keys.concat(["vt_cv", "sigh_times_s", "sigh_scale", "hold_intervals_s", "hold_phase"]);
    if (mech()) keys.push("swallow_times_s", "obstructive_intervals_s");
    keys = keys.concat(["belt_clip_quantile", "ac_highpass_hz", "loose_intervals_s", "noise_level",
      "heart_rate_bpm", "rsa_amp_bpm", "mayer_amp_bpm", "qrs_mod_depth",
      "mri_tr_s", "mri_shots_per_tr", "mri_pe_scale_mm_per_l", "mri_polarity",
      "capno_delay_s", "dead_space_l", "thermistor_tau_s"]);
    if (!mech()) keys = keys.filter(function (k) { return S.MECH_KEYS.indexOf(k) < 0; });
    var lines = keys.map(function (k) { return "    " + k + "=" + pyVal(p[k]) + ","; });
    return "from phrenic import simulate_respiration\n\nsim = simulate_respiration(\n" + lines.join("\n") + "\n)\n";
  }

  // ------------------------------------------------------------------
  // Drawing
  // ------------------------------------------------------------------
  function setupCanvas(cv, w, h) {
    var dpr = window.devicePixelRatio || 1, wp = Math.round(w * dpr), hp = Math.round(h * dpr);
    if (cv.width !== wp || cv.height !== hp) {
      cv.style.width = w + "px"; cv.style.height = h + "px";
      cv.width = wp; cv.height = hp;
    }
    var ctx = cv.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    return ctx;
  }

  function range(arrs) {
    var lo = Infinity, hi = -Infinity;
    arrs.forEach(function (a) { for (var i = 0; i < a.length; i++) { var v = a[i]; if (v < lo) lo = v; if (v > hi) hi = v; } });
    if (!isFinite(lo)) { lo = -1; hi = 1; }
    if (hi - lo < 1e-9) { lo -= 0.5; hi += 0.5; }
    return [lo, hi];
  }
  function rescale(a, lo, hi) {
    var r = range([a]), out = new Float64Array(a.length), k = (hi - lo) / (r[1] - r[0]);
    for (var i = 0; i < a.length; i++) out[i] = lo + (a[i] - r[0]) * k;
    return out;
  }

  function drawSeries(ctx, s, X, Y) {
    var t = s.t, y = s.y, n = t.length;
    if (!n) return;
    ctx.save();
    ctx.globalAlpha = s.alpha || 1;
    ctx.strokeStyle = ctx.fillStyle = s.color;
    ctx.lineWidth = s.width || 1.25;
    ctx.lineJoin = "round";
    ctx.setLineDash(s.dash || []);
    if (s.dots) {
      for (var d = 0; d < n; d++) { ctx.beginPath(); ctx.arc(X(t[d]), Y(y[d]), 2.6, 0, 2 * Math.PI); ctx.fill(); }
      ctx.restore();
      return;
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

  function stripSeries(k, sim) {
    var T = sim.time, V = sim.volume, ov = { color: ACCENT, alpha: 0.6, width: 1.1 }, out = { main: [], overlay: [] };
    function o(t, y) { return Object.assign({ t: t, y: y }, ov); }
    if (k === "flow") out.main.push({ t: T, y: sim.flow, color: INK });
    else if (k === "pressure") {
      var r = range([sim.pressure]), half = Math.max(Math.abs(r[1] - 0.1), Math.abs(r[0] - 0.1)), fr = range([sim.flow]);
      var kf = half / Math.max(Math.abs(fr[0]), Math.abs(fr[1]), 1e-9), lin = new Float64Array(sim.n);
      for (var i = 0; i < sim.n; i++) lin[i] = 0.1 + sim.flow[i] * kf;
      out.main.push({ t: T, y: sim.pressure, color: INK });
      out.overlay.push(o(T, lin));
    } else if (k === "bands") {
      var rcf = sim.params.rc_fraction, tr = new Float64Array(sim.n), ta = new Float64Array(sim.n);
      for (var j = 0; j < sim.n; j++) { tr[j] = rcf * V[j]; ta[j] = (1 - rcf) * V[j]; }
      out.main.push({ t: T, y: sim.rc, color: INK }, { t: T, y: sim.ab, color: BLUE });
      out.overlay.push(o(T, tr), o(T, ta));
    } else if (k === "bandsum") {
      var sum = new Float64Array(sim.n);
      for (var m = 0; m < sim.n; m++) sum[m] = sim.rc[m] + sim.ab[m];
      out.main.push({ t: T, y: sum, color: INK });
      out.overlay.push(o(T, V));
    } else if (k === "belt") {
      var off = S.median(sim.belt) - S.median(sim.beltSource), src = new Float64Array(sim.n);
      for (var b = 0; b < sim.n; b++) src[b] = sim.beltSource[b] + off;
      out.main.push({ t: T, y: sim.belt, color: INK });
      out.overlay.push(o(T, src));
      out.rangeWithOverlay = true;
      if (sim.rail !== null) out.rail = sim.rail;
    } else if (k === "ecg") {
      var er = range([sim.ecg]);
      out.main.push({ t: sim.ecgTime, y: sim.ecg, color: INK, width: 1 });
      out.overlay.push(Object.assign(o(T, rescale(V, er[0] + 0.15 * (er[1] - er[0]), er[1] - 0.15 * (er[1] - er[0]))), { alpha: 0.45 }));
    } else if (k === "ppg") {
      var pr = range([sim.ppg]);
      out.main.push({ t: T, y: sim.ppg, color: INK });
      out.overlay.push(Object.assign(o(T, rescale(V, pr[0] + 0.15 * (pr[1] - pr[0]), pr[1] - 0.15 * (pr[1] - pr[0]))), { alpha: 0.45 }));
    } else if (k === "capno" || k === "imped" || k === "megAp" || k === "megPitch") {
      var y = sim[k], yr = range([y]), ref = k === "imped" ? sim.rc : V;
      out.main.push({ t: T, y: y, color: INK });
      out.overlay.push(Object.assign(o(T, rescale(ref, yr[0] + 0.1 * (yr[1] - yr[0]), yr[1] - 0.1 * (yr[1] - yr[0]))), { alpha: 0.45 }));
    } else if (k === "therm") {
      out.main.push({ t: T, y: sim.therm, color: INK });
      out.overlay.push(o(T, sim.flow));
      out.rangeWithOverlay = true;
    } else if (k === "bold") {
      out.main.push({ t: sim.mriVolTime, y: sim.bold, color: INK });
      out.main.push({ t: sim.mriVolTime, y: sim.bold, color: INK, dots: true });
    } else if (k === "effort") out.main.push({ t: T, y: sim.pmus, color: INK });
    else if (k === "mri") {
      out.main.push({ t: sim.mriSubTime, y: sim.mriSub, color: INK });
      out.main.push({ t: sim.mriVolTime, y: sim.mriVol, color: BLUE, dash: [4, 3], width: 1.2 });
      out.main.push({ t: sim.mriVolTime, y: sim.mriVol, color: BLUE, dots: true });
      out.overlay.push(o(T, sim.pe));
      out.rangeWithOverlay = true;
    }
    return out;
  }

  function eventSpans(sim, beltShown) {
    var spans = [];
    sim.sighWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(166,62,43,0.07)", label: "Sigh", color: ACCENT }); });
    sim.holdWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(32,91,144,0.09)", label: "Breath hold", color: BLUE }); });
    (sim.obstructiveWindows || []).forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(32,91,144,0.14)", label: "Obstructive apnoea", color: BLUE }); });
    sim.swallowWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(21,33,43,0.10)", label: "Swallow", color: INK }); });
    if (beltShown) {
      sim.looseWindows.forEach(function (w) { spans.push({ a: w[0], b: w[1], fill: "rgba(21,33,43,0.07)", label: "Loose strap", color: INK }); });
      var start = -1, labelled = false;
      for (var i = 0; i <= sim.n; i++) {
        var c = i < sim.n && sim.clipped[i];
        if (c && start < 0) start = i;
        if (!c && start >= 0) {
          spans.push({ a: start / sim.fs, b: i / sim.fs, fill: "rgba(166,62,43,0.16)", label: labelled ? null : "Belt clipped", color: ACCENT });
          labelled = true; start = -1;
        }
      }
    }
    return spans;
  }

  function wrapText(ctx, text, x, y, maxW, lh, maxY) {
    var words = text.split(" "), line = "", lines = 0;
    function put(s) { if (maxY === undefined || y + lines * lh <= maxY) ctx.fillText(s, x, y + lines * lh); lines++; }
    words.forEach(function (w) {
      var test = line ? line + " " + w : w;
      if (ctx.measureText(test).width > maxW && line) { put(line); line = w; } else line = test;
    });
    if (line) put(line);
    return lines;
  }

  function countLines(ctx, text, maxW) {
    var words = text.split(" "), line = "", lines = 0;
    words.forEach(function (w) {
      var test = line ? line + " " + w : w;
      if (ctx.measureText(test).width > maxW && line) { lines++; line = w; } else line = test;
    });
    return lines + (line ? 1 : 0);
  }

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
  function timeStep(span) { return span <= 6 ? 1 : span <= 12 ? 2 : span <= 40 ? 5 : 10; }
  function tickText(v, step) { var d = step >= 1 ? 0 : step >= 0.1 ? 1 : step >= 0.01 ? 2 : 3; return fix(v, d).replace("-", "\u2212"); }

  var geom = null;
  function drawStrips(sim, t0, span) {
    var cv = $("strips"), W = cv.parentElement.clientWidth, narrow = W < 700;
    var keys = state.order.filter(function (k) { return state.shown[k] && available(k); });
    var total = narrow ? 460 : 620, h = keys.length ? clamp(total / keys.length, 64, 250) : 0;
    var top = 22, axisH = 30, H = keys.length ? top + h * keys.length + axisH : 60;
    var ctx = setupCanvas(cv, W, H);
    geom = null;
    if (!keys.length) {
      ctx.fillStyle = MUTED; ctx.font = "14px " + SANS; ctx.fillText("No recordings selected.", 0, 30);
      return;
    }
    var nameW = narrow ? 80 : 128, x0 = nameW + 42, x1 = W - 6, plotH = h * keys.length, off = sim.labelOffset || 0;
    function X(t) { return x0 + (t - t0) / span * (x1 - x0); }
    geom = { x0: x0, x1: x1, t0: t0, span: span, top: top, bottom: top + plotH };

    var spans = eventSpans(sim, keys.indexOf("belt") >= 0), lastRight = -Infinity;
    ctx.save();
    ctx.beginPath(); ctx.rect(x0, 0, x1 - x0, H); ctx.clip();
    spans.forEach(function (sp) {
      ctx.fillStyle = sp.fill;
      ctx.fillRect(X(sp.a), top, Math.max(1.5, X(sp.b) - X(sp.a)), plotH);
    });
    ctx.font = "12px " + SANS;
    spans.slice().sort(function (p, q) { return p.a - q.a; }).forEach(function (sp) {
      if (!sp.label || X(sp.b) < x0 || X(sp.a) > x1) return;
      var cx = X((Math.max(sp.a, t0) + Math.min(sp.b, t0 + span)) / 2), w = ctx.measureText(sp.label).width, left = clamp(cx - w / 2, x0, x1 - w);
      if (left < lastRight + 8) return;
      ctx.fillStyle = sp.color; ctx.fillText(sp.label, left, 14);
      lastRight = left + w;
    });
    ctx.restore();

    // Time grid on absolute seconds.
    var step = timeStep(span), minor = step >= 5 ? 1 : step / 2, a0 = off + t0, s;
    for (s = Math.ceil(a0 / minor - 1e-9) * minor; s <= a0 + span + 1e-9; s += minor) {
      var major = Math.abs(s / step - Math.round(s / step)) < 1e-6, gx = Math.round(X(s - off)) + 0.5;
      ctx.strokeStyle = major ? LINE : GRID; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(gx, top); ctx.lineTo(gx, top + plotH); ctx.stroke();
    }
    ctx.fillStyle = MUTED; ctx.font = "12px " + SANS; ctx.textAlign = "center";
    for (s = Math.ceil(a0 / step - 1e-9) * step; s <= a0 + span + 1e-9; s += step) {
      var lx = X(s - off);
      if (lx > x0 + 6 && lx < x1 - 6) ctx.fillText(String(+s.toFixed(3)), lx, top + plotH + 16);
    }
    ctx.fillText("Time (s)", (x0 + x1) / 2, Math.min(H - 2, top + plotH + 29));
    ctx.textAlign = "left";

    keys.forEach(function (k, idx) {
      var yTop = top + idx * h, yBot = yTop + h, ser = stripSeries(k, sim);
      ctx.strokeStyle = LINE; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(0, Math.round(yBot) + 0.5); ctx.lineTo(x1, Math.round(yBot) + 0.5); ctx.stroke();
      var list = ser.main.slice();
      if (ser.rangeWithOverlay && state.overlay) list = list.concat(ser.overlay);
      var r = rangeVis(list, t0, t0 + span);
      if (sim.live) r = steadyRange(k, r);
      var pad = (r[1] - r[0]) * 0.08, lo = r[0] - pad, hi = r[1] + pad;
      function Y(v) { return yBot - 6 - (v - lo) / (hi - lo) * (h - 12); }
      // y axis: a few round values, labelled just left of the plot.
      var ticks = niceTicks(r[0], r[1], clamp(Math.floor(h / 28), 2, 5)), tstep = ticks.length > 1 ? ticks[1] - ticks[0] : 1;
      ctx.font = "11px " + SANS; ctx.textAlign = "right";
      ticks.forEach(function (v) {
        var ty = Math.round(Y(v)) + 0.5;
        if (ty < yTop + 6 || ty > yBot - 3) return;
        ctx.strokeStyle = GRID; ctx.beginPath(); ctx.moveTo(x0, ty); ctx.lineTo(x1, ty); ctx.stroke();
        ctx.strokeStyle = MUTED; ctx.beginPath(); ctx.moveTo(x0 - 4, ty); ctx.lineTo(x0, ty); ctx.stroke();
        ctx.fillStyle = MUTED; ctx.fillText(tickText(v, tstep), x0 - 6, ty + 4);
      });
      ctx.textAlign = "left";
      ctx.strokeStyle = LINE; ctx.beginPath(); ctx.moveTo(x0 + 0.5, yTop + 4); ctx.lineTo(x0 + 0.5, yBot - 2); ctx.stroke();
      ctx.save();
      ctx.beginPath(); ctx.rect(x0, yTop, x1 - x0, h); ctx.clip();
      if (state.overlay) ser.overlay.forEach(function (o) { drawSeries(ctx, o, X, Y); });
      if (ser.rail !== undefined) {
        ctx.strokeStyle = ACCENT; ctx.setLineDash([5, 4]); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(x0, Y(ser.rail)); ctx.lineTo(x1, Y(ser.rail)); ctx.stroke(); ctx.setLineDash([]);
      }
      ser.main.forEach(function (m) { drawSeries(ctx, m, X, Y); });
      ctx.restore();
      ctx.fillStyle = INK; ctx.font = "500 13.5px " + SANS;
      var used = wrapText(ctx, STRIPS[k].name, 0, yTop + 18, nameW - 6, 16, yBot - 4);
      ctx.fillStyle = MUTED; ctx.font = "11.5px " + SANS;
      var unitY = yTop + 18 + used * 16, unitLines = countLines(ctx, STRIPS[k].unit, nameW - 6);
      if (unitY + (unitLines - 1) * 14 <= yBot - 4) wrapText(ctx, STRIPS[k].unit, 0, unitY, nameW - 6, 14);
    });
  }

  function niceTicks(lo, hi, n) {
    var span = hi - lo, raw = span / n, mag = Math.pow(10, Math.floor(Math.log10(raw))), steps = [1, 2, 2.5, 5, 10], st = mag;
    for (var i = 0; i < steps.length; i++) if (raw <= steps[i] * mag) { st = steps[i] * mag; break; }
    var out = [];
    for (var v = Math.ceil(lo / st) * st; v <= hi + 1e-9; v += st) out.push(+v.toFixed(6));
    return out;
  }

  function drawLoop(cv, sim, summary, xs, ys, xLabel, yLabel, xFromZero, key) {
    var W = cv.parentElement.clientWidth, H = clamp(Math.round(W * 0.85), 190, 280), ctx = setupCanvas(cv, W, H);
    var box = { l: 46, r: W - 8, t: 8, b: H - 36 }, rows = summary.breaths;
    var segs = rows.map(function (rw) {
      return { lo: Math.round(rw.start * sim.fs), hi: Math.min(sim.n - 1, Math.round(rw.end * sim.fs)), sigh: rw.sigh };
    });
    // Live view: the breath in progress, drawn up to the newest sample.
    if (summary.current && summary.current[1] > summary.current[0]) segs.push({ lo: summary.current[0], hi: summary.current[1], current: true });
    if (!segs.length) { ctx.fillStyle = MUTED; ctx.font = "13px " + SANS; ctx.fillText("No complete breaths in view.", box.l, 30); return; }
    var xr = [Infinity, -Infinity], yr = [Infinity, -Infinity];
    segs.forEach(function (sg) {
      for (var i = sg.lo; i <= sg.hi; i++) {
        xr[0] = Math.min(xr[0], xs[i]); xr[1] = Math.max(xr[1], xs[i]); yr[0] = Math.min(yr[0], ys[i]); yr[1] = Math.max(yr[1], ys[i]);
      }
    });
    if (xFromZero) xr[0] = Math.min(0, xr[0]);
    if (sim.live && key) { xr = steadyRange(key + "x", xr); yr = steadyRange(key + "y", yr); }
    var xp = (xr[1] - xr[0]) * 0.06 || 0.1, yp = (yr[1] - yr[0]) * 0.08 || 0.1;
    if (!xFromZero) xr[0] -= xp;
    xr[1] += xp; yr[0] -= yp; yr[1] += yp;
    function X(v) { return box.l + (v - xr[0]) / (xr[1] - xr[0]) * (box.r - box.l); }
    function Y(v) { return box.b - (v - yr[0]) / (yr[1] - yr[0]) * (box.b - box.t); }
    ctx.font = "11.5px " + SANS; ctx.fillStyle = MUTED; ctx.strokeStyle = GRID; ctx.lineWidth = 1;
    niceTicks(xr[0], xr[1], 4).forEach(function (v) {
      ctx.beginPath(); ctx.moveTo(Math.round(X(v)) + 0.5, box.t); ctx.lineTo(Math.round(X(v)) + 0.5, box.b); ctx.stroke();
      ctx.textAlign = "center"; ctx.fillText(String(v), X(v), box.b + 14);
    });
    niceTicks(yr[0], yr[1], 4).forEach(function (v) {
      ctx.beginPath(); ctx.moveTo(box.l, Math.round(Y(v)) + 0.5); ctx.lineTo(box.r, Math.round(Y(v)) + 0.5); ctx.stroke();
      ctx.textAlign = "right"; ctx.fillText(String(v), box.l - 5, Y(v) + 4);
    });
    ctx.strokeStyle = LINE;
    ctx.beginPath(); ctx.moveTo(box.l, box.t); ctx.lineTo(box.l, box.b); ctx.lineTo(box.r, box.b); ctx.stroke();
    if (yr[0] < 0 && yr[1] > 0) {
      ctx.strokeStyle = "#b9b7af"; ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(box.l, Y(0)); ctx.lineTo(box.r, Y(0)); ctx.stroke(); ctx.setLineDash([]);
    }
    ctx.textAlign = "center"; ctx.fillStyle = MUTED; ctx.fillText(xLabel, (box.l + box.r) / 2, H - 6);
    ctx.save(); ctx.translate(11, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(yLabel, 0, 0); ctx.restore();
    ctx.textAlign = "left";
    var lastNormal = -1, hasCurrent = segs.some(function (sg) { return sg.current; });
    if (!hasCurrent) segs.forEach(function (sg, i) { if (!sg.sigh) lastNormal = i; });
    ctx.save();
    ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    segs.forEach(function (sg, i) {
      ctx.beginPath();
      for (var j = sg.lo; j <= sg.hi; j++) { if (j === sg.lo) ctx.moveTo(X(xs[j]), Y(ys[j])); else ctx.lineTo(X(xs[j]), Y(ys[j])); }
      var bold = sg.current || i === lastNormal;
      ctx.strokeStyle = sg.sigh ? ACCENT : INK;
      ctx.globalAlpha = bold ? 1 : sg.sigh ? 0.7 : 0.28;
      ctx.lineWidth = bold ? 1.8 : 1.1;
      ctx.stroke();
      if (sg.current) {
        ctx.fillStyle = ACCENT;
        ctx.beginPath(); ctx.arc(X(xs[sg.hi]), Y(ys[sg.hi]), 3.5, 0, 2 * Math.PI); ctx.fill();
      }
    });
    ctx.restore();
  }

  function drawNumbers(summary) {
    function v(x, d) { return isFinite(x) ? fix(x, d) : "\u2013"; }
    var rows = [
      [v(summary.rate, 1), "breaths per minute"],
      [v(summary.vt, 2), "litres per breath (tidal volume)"],
      [v(summary.tptef, 2), "tPTEF/Te: when expiratory flow peaks, as a share of breathing out"],
      [v(summary.vee, 2), "litres left in the lungs at the end of breathing out (Vee)"],
      [isFinite(summary.phase) ? fix(summary.phase, 0) + "\u00b0" : "\u2013", "chest\u2013abdomen phase (negative: abdomen first)"]
    ];
    if (mech() && isFinite(summary.pmus)) rows.push([v(summary.pmus, 1), "cmH\u2082O peak breathing muscle effort"]);
    $("numbers").innerHTML = rows.map(function (r) { return "<dt>" + r[0] + "</dt><dd>" + r[1] + "</dd>"; }).join("");
  }

  // ------------------------------------------------------------------
  // Main loop
  // ------------------------------------------------------------------
  var lastSim = null, pending = false;
  function schedule() {
    if (isRec()) return;
    if (live()) { applyLiveSettings(); liveDirty = true; return; }
    if (pending) return;
    pending = true;
    requestAnimationFrame(function () { pending = false; render(); });
  }

  // Live view: the stream runs on the animation clock and the strips scroll. A hidden tab
  // pauses the clock, because each frame advances by at most 0.1 s.
  var stream = null, liveClock = 0, lastTs = null, liveRaf = null, liveDirty = true, lastLower = 0, liveRanges = {};

  function startLive() {
    var p = liveParams();
    stream = new Live(p);
    liveClock = 0;
    try { liveClock = 91; stream.advanceTo(liveClock); $("status").textContent = ""; }
    catch (err) { $("status").textContent = "These settings don\u2019t fit together: " + err.message + "."; }
    lastTs = null; liveDirty = true; liveRanges = {};
    if (liveRaf === null) liveRaf = requestAnimationFrame(tick);
  }

  function stopLive() {
    if (liveRaf !== null) cancelAnimationFrame(liveRaf);
    liveRaf = null; stream = null;
  }

  function applyLiveSettings() {
    if (!stream) return;
    var p = liveParams();
    if (p.fs !== stream.fs || p.seed !== stream.seed) { startLive(); return; }
    stream.p = p;
  }

  // Strip scales widen at once and narrow slowly, so the traces don't jump as they scroll.
  function steadyRange(k, r) {
    var old = liveRanges[k];
    if (!old) { liveRanges[k] = r.slice(); return r; }
    var lo = r[0] < old[0] ? r[0] : old[0] + (r[0] - old[0]) * 0.04;
    var hi = r[1] > old[1] ? r[1] : old[1] + (r[1] - old[1]) * 0.04;
    liveRanges[k] = [lo, hi];
    return [lo, hi];
  }

  function tick(ts) {
    liveRaf = requestAnimationFrame(tick);
    if (!stream) return;
    var dt = lastTs === null ? 0 : Math.min(0.1, (ts - lastTs) / 1000);
    lastTs = ts;
    try {
      if (!state.paused) { liveClock += dt * state.speed; stream.advanceTo(liveClock); liveDirty = true; }
      if (!liveDirty) return;
      liveDirty = false;
      var win = stream.window(state.span, 0.02);
      lastSim = win;
      drawStrips(win, 0, state.span);
      var done = win.breaths.slice(-5), loops = {
        breaths: done.map(function (b) { return { start: b.lo / win.fs, end: b.hi / win.fs, sigh: b.sigh }; }),
        current: [done.length ? done[done.length - 1].hi : Math.max(0, win.n - 5 * win.fs), win.n - 1]
      };
      drawLoop($("fv"), win, loops, win.volume, win.flow, "Volume above resting level (L)", "Flow (L/s), breathing in up", true, "fv");
      drawLoop($("km"), win, loops, win.ab, win.rc, "Abdomen band (L)", "Chest band (L)", false, "km");
      if (anatomy && !anatState.hidden) anatomy.update(stream.anatomyFrame());
      if (ts - lastLower > 250 || state.paused) {
        lastLower = ts;
        drawNumbers(stream.summary());
        $("pyCode").textContent = pythonCall();
      }
      window.__simOK = true;
    } catch (err) {
      $("status").textContent = "These settings don\u2019t fit together: " + err.message + ".";
      state.paused = true; syncEvents();
    }
  }

  // Zoom steps for the time axis. The live view keeps 90 s; a snapshot shows up to its length.
  var SPANS = [5, 10, 15, 20, 30, 45, 60, 90];
  function maxSpan() { return live() ? 90 : state.duration_s; }
  function shownSpan() { return Math.min(state.span, maxSpan()); }
  function snapshotT0() { var sp = shownSpan(); state.viewStart = clamp(state.viewStart, 0, Math.max(0, state.duration_s - sp)); return state.viewStart; }
  function drawSnapshotStrips() { if (lastSim && !lastSim.live) drawStrips(lastSim, snapshotT0(), shownSpan()); }
  function zoom(dir, anchor) {
    var cur = shownSpan(), next = cur, i;
    if (dir < 0) { for (i = SPANS.length - 1; i >= 0; i--) if (SPANS[i] < cur - 1e-9) { next = SPANS[i]; break; } }
    else { next = maxSpan(); for (i = 0; i < SPANS.length; i++) if (SPANS[i] > cur + 1e-9) { next = Math.min(SPANS[i], maxSpan()); break; } }
    if (next === cur) return;
    if (!live()) {
      var t0 = snapshotT0(), a = anchor === undefined ? t0 + cur / 2 : anchor;
      state.viewStart = a - (a - t0) * next / cur;
    }
    state.span = next;
    syncZoom();
    if (live()) { liveRanges = {}; liveDirty = true; } else drawSnapshotStrips();
  }
  function syncZoom() {
    var sp = shownSpan();
    $("spanLabel").textContent = sp + " s";
    $("zoomIn").disabled = sp <= SPANS[0];
    $("zoomOut").disabled = sp >= maxSpan();
  }

  function render() {
    var sim;
    try {
      sim = S.simulate(simParams());
      $("status").textContent = "";
    } catch (err) {
      $("status").textContent = "These settings don\u2019t fit together: " + err.message + ". Try a shorter hold or a longer recording.";
      return;
    }
    lastSim = sim;
    var summary = S.breathSummary(sim);
    drawSnapshotStrips();
    drawLoop($("fv"), sim, summary, sim.volume, sim.flow, "Volume above resting level (L)", "Flow (L/s), breathing in up", true);
    drawLoop($("km"), sim, summary, sim.ab, sim.rc, "Abdomen band (L)", "Chest band (L)", false);
    drawNumbers(summary);
    if (anatomy && !anatState.hidden) anatomy.update(snapshotAnatomyFrame(sim, snapInspectT));
    $("pyCode").textContent = pythonCall();
    syncZoom();
    window.__simOK = true;
  }

  // ------------------------------------------------------------------
  // Anatomy panel (Bell jar · Diagram · 3D + Concept B / Concept D Expand)
  // ------------------------------------------------------------------
  var anatState = { hidden: false, expanded: false, mode: "3d" };
  var snapInspectT = null;
  var anatomy = window.BreathAnatomy && $("anatHost") ? new window.BreathAnatomy($("anatHost")) : null;
  if (anatomy) anatState.mode = anatomy.mode;

  function snapshotAnatomyFrame(sim, tQuery) {
    if (!sim || !sim.n) return null;
    var t0 = snapshotT0(), sp = shownSpan();
    var t = (tQuery !== null && tQuery !== undefined && isFinite(tQuery)) ? clamp(tQuery, 0, sim.params.duration_s) : (t0 + sp * 0.35);
    var k = clamp(Math.round(t * sim.fs), 0, sim.n - 1);
    var vol = sim.volume[k], pmus = sim.pmus ? sim.pmus[k] : 0;
    var beats = sim.beats || [], beatFlash = 0;
    for (var b = 0; b < beats.length; b++) {
      var dtb = t - beats[b];
      if (dtb >= 0 && dtb < 0.28) { beatFlash = Math.max(beatFlash, Math.exp(-Math.pow((dtb - 0.05) / 0.065, 2))); }
    }
    var vMid = S.median(sim.volume);
    return {
      t: t, flow: sim.flow[k], vol: vol,
      vFast: sim.volFast ? sim.volFast[k] : 0.5 * vol,
      vSlow: sim.volSlow ? sim.volSlow[k] : 0.5 * vol,
      rc: sim.rc[k], ab: sim.ab[k], pmus: pmus,
      alv: sim.alveolar ? sim.alveolar[k] : (sim.flow[k] * -4.0),
      closed: sim.closed ? !!sim.closed[k] : false,
      clipped: sim.clipped ? !!sim.clipped[k] : false,
      co2: sim.capno ? sim.capno[k] : 0,
      beatFlash: beatFlash, hr: sim.params.heart_rate_bpm || 68,
      het: sim.params.ventilation_heterogeneity || 0,
      vMid: vMid, vt: sim.params.vt_l || 0.5, rcFrac: sim.params.rc_fraction || 0.4
    };
  }

  function syncAnatomyUI() {
    var panel = $("anatPanel"), deck = $("lowerDeck"), ws = $("workspace"), slot = $("theatreSlot");
    if (!panel) return;
    panel.hidden = anatState.hidden;
    $("anatShow").hidden = !anatState.hidden;
    deck.classList.toggle("no-anat", anatState.hidden);
    var useTheatre = anatState.expanded && !anatState.hidden;
    ws.classList.toggle("theatre", useTheatre);
    if (useTheatre && panel.parentNode !== slot) slot.appendChild(panel);
    else if (!useTheatre && panel.parentNode !== deck) deck.insertBefore(panel, deck.firstChild);
    $("anatExpand").textContent = useTheatre ? "Collapse" : "Expand";
    $("anatReset").hidden = anatState.mode !== "3d";
    var showLayers = anatState.mode !== "jar";
    $("anatHeart").parentNode.hidden = !showLayers;
    $("anatRibs").parentNode.hidden = !showLayers;
    $("anatBelt").parentNode.hidden = !showLayers;
    document.querySelectorAll("[data-anat]").forEach(function (b) {
      b.classList.toggle("active", b.dataset.anat === anatState.mode);
    });
    if (anatomy && !anatState.hidden) {
      anatomy.resize();
      if (live() && stream) anatomy.update(stream.anatomyFrame());
      else if (lastSim && !lastSim.live) anatomy.update(snapshotAnatomyFrame(lastSim, snapInspectT));
    }
    schedule();
  }

  document.querySelectorAll("[data-anat]").forEach(function (b) {
    b.addEventListener("click", function () {
      if (!anatomy) return;
      anatState.mode = b.dataset.anat;
      anatomy.setMode(anatState.mode);
      anatState.mode = anatomy.mode;
      syncAnatomyUI();
    });
  });
  $("anatHeart").addEventListener("change", function (e) { if (anatomy) anatomy.setLayers({ heart: e.target.checked }); });
  $("anatRibs").addEventListener("change", function (e) { if (anatomy) anatomy.setLayers({ ribs: e.target.checked }); });
  $("anatBelt").addEventListener("change", function (e) { if (anatomy) anatomy.setLayers({ belt: e.target.checked }); });
  $("anatReset").addEventListener("click", function () { if (anatomy) anatomy.resetCamera(); });
  $("anatExpand").addEventListener("click", function () {
    anatState.expanded = !anatState.expanded;
    if (anatState.expanded && !narrowQuery.matches) { $("tool").classList.add("collapsed"); syncSideToggle(); }
    syncAnatomyUI();
  });
  $("anatHide").addEventListener("click", function () { anatState.hidden = true; anatState.expanded = false; syncAnatomyUI(); });
  $("anatShow").addEventListener("click", function () { anatState.hidden = false; syncAnatomyUI(); });

  // ------------------------------------------------------------------
  // Wiring
  // ------------------------------------------------------------------
  $("breathingSel").innerHTML = ["Rest and posture", "Airways and lungs", "Sleep"].map(function (g) {
    return '<optgroup label="' + g + '">' + BREATHING.filter(function (b) { return b[2] === g; })
      .map(function (b) { return '<option value="' + b[0] + '">' + b[1] + '</option>'; }).join("") + '</optgroup>';
  }).join("") + '<option value="custom" disabled>Custom settings</option>';
  $("problemSel").innerHTML = '<option value="">None</option>' +
    PROBLEMS.map(function (p) { return '<option value="' + p[0] + '">' + p[1] + '</option>'; }).join("");
  $("breathingSel").addEventListener("change", function (e) { choosePreset(e.target.value); });
  $("problemSel").addEventListener("change", function (e) { chooseProblem(e.target.value); });
  // Settings: a sidebar that hides on wide screens, a drawer over the page on narrow ones.
  var narrowQuery = window.matchMedia("(max-width: 980px)");
  function syncSideToggle() {
    var tool = $("tool"), btn = $("sideToggle"), narrow = narrowQuery.matches;
    var open = narrow ? tool.classList.contains("drawer") : !tool.classList.contains("collapsed");
    btn.setAttribute("aria-expanded", String(open));
    btn.innerHTML = narrow || !open ? "\u2630 Settings" : "\u2630 Hide settings";
  }
  $("sideToggle").addEventListener("click", function () {
    var tool = $("tool");
    if (narrowQuery.matches) tool.classList.toggle("drawer");
    else {
      tool.classList.toggle("collapsed");
      try { localStorage.setItem("breathSimSidebar", tool.classList.contains("collapsed") ? "hidden" : "shown"); } catch (e) { /* private mode */ }
    }
    syncSideToggle(); liveRanges = {}; if (isRec()) { if (window.ReconstructView) window.ReconstructView.resize(); } else schedule();
  });
  $("sideClose").addEventListener("click", function () { $("tool").classList.remove("drawer"); syncSideToggle(); });
  narrowQuery.addEventListener("change", function () { $("tool").classList.remove("drawer"); syncSideToggle(); schedule(); });
  try { if (localStorage.getItem("breathSimSidebar") === "hidden") $("tool").classList.add("collapsed"); } catch (e) { /* private mode */ }
  syncSideToggle();
  $("stripsAll").addEventListener("click", function (e) { e.preventDefault(); state.order.forEach(function (k) { state.shown[k] = true; }); renderStripList(); schedule(); });
  $("stripsNone").addEventListener("click", function (e) { e.preventDefault(); state.order.forEach(function (k) { state.shown[k] = false; }); renderStripList(); schedule(); });
  document.querySelectorAll("[data-mode]").forEach(function (b) {
    b.addEventListener("click", function () { state.mode = b.dataset.mode; renderControls(); });
  });
  document.querySelectorAll("[data-names]").forEach(function (b) {
    b.addEventListener("click", function () { state.names = b.dataset.names; renderControls(); });
  });
  document.querySelectorAll("[data-view]").forEach(function (b) { b.addEventListener("click", function () { setView(b.dataset.view); }); });
  $("pause").addEventListener("click", togglePause);
  document.querySelectorAll("[data-speed]").forEach(function (b) {
    b.addEventListener("click", function () { state.speed = Number(b.dataset.speed); syncEvents(); });
  });
  $("zoomIn").addEventListener("click", function () { zoom(-1); });
  $("zoomOut").addEventListener("click", function () { zoom(1); });

  // Recordings canvas: Ctrl/Cmd + scroll (or a trackpad pinch) zooms; in a snapshot, dragging
  // or scrolling sideways pans and a click places or removes an event.
  var cv = $("strips"), drag = null, wheelAcc = 0;
  function timeAt(clientX) {
    var x = clientX - cv.getBoundingClientRect().left;
    return geom.t0 + (x - geom.x0) / (geom.x1 - geom.x0) * geom.span;
  }
  cv.addEventListener("wheel", function (e) {
    if (!geom) return;
    if (e.ctrlKey || e.metaKey) {
      e.preventDefault();
      wheelAcc += e.deltaY;
      if (Math.abs(wheelAcc) > 40) { zoom(wheelAcc > 0 ? 1 : -1, timeAt(e.clientX)); wheelAcc = 0; }
    } else if (!live() && Math.abs(e.deltaX) > Math.abs(e.deltaY)) {
      e.preventDefault();
      state.viewStart += e.deltaX / (geom.x1 - geom.x0) * geom.span;
      drawSnapshotStrips();
    }
  }, { passive: false });
  cv.addEventListener("pointerdown", function (e) {
    if (!geom || live()) return;
    drag = { x: e.clientX, start: snapshotT0(), moved: false };
    cv.setPointerCapture(e.pointerId);
  });
  cv.addEventListener("pointermove", function (e) {
    if (!drag && !live() && lastSim && !lastSim.live && anatomy && !anatState.hidden) {
      var ht = timeAt(e.clientX);
      if (ht !== null) { snapInspectT = ht; anatomy.update(snapshotAnatomyFrame(lastSim, ht)); }
    }
    if (!drag) return;
    var dx = e.clientX - drag.x;
    if (Math.abs(dx) > 4) drag.moved = true;
    if (drag.moved) { state.viewStart = drag.start - dx / (geom.x1 - geom.x0) * geom.span; drawSnapshotStrips(); }
  });
  cv.addEventListener("pointerup", function (e) {
    var d = drag;
    drag = null;
    if (!d || d.moved || !geom) return;
    var y = e.clientY - cv.getBoundingClientRect().top, x = e.clientX - cv.getBoundingClientRect().left;
    if (x < geom.x0 || x > geom.x1 || y < geom.top || y > geom.bottom) return;
    placeEvent(timeAt(e.clientX));
  });
  cv.addEventListener("pointercancel", function () { drag = null; });
  $("overlay").addEventListener("change", function (e) { state.overlay = e.target.checked; schedule(); });
  $("copyPy").addEventListener("click", function () {
    var text = pythonCall(), status = $("copyStatus");
    function done(ok) { status.textContent = ok ? "Copied." : "Select the call below and copy it."; setTimeout(function () { status.textContent = ""; }, 2500); }
    if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(text).then(function () { done(true); }, function () { done(false); });
    else {
      var ta = document.createElement("textarea");
      ta.value = text; document.body.appendChild(ta); ta.select();
      var ok = false;
      try { ok = document.execCommand("copy"); } catch (e) { ok = false; }
      document.body.removeChild(ta); done(ok);
    }
  });
  var resizeTimer = null;
  window.addEventListener("resize", function () { clearTimeout(resizeTimer); resizeTimer = setTimeout(function () { if (isRec()) { if (window.ReconstructView) window.ReconstructView.resize(); return; } if (anatomy) anatomy.resize(); schedule(); }, 120); });

  if (/[?&]view=snapshot/.test(location.search)) state.view = "snapshot";
  else if (/[?&]view=reconstruct/.test(location.search)) state.view = "reconstruct";
  renderEvents();
  renderControls();
  renderStripList();
  syncZoom();
  syncAnatomyUI();
  syncViewShell();
  if (isRec()) { if (window.ReconstructView) window.ReconstructView.activate(); }
  else if (live()) startLive();
  else render();
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(schedule);
})();

