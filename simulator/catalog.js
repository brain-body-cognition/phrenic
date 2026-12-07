/* Presets, recording problems and Lab control definitions shared by the workspaces. */
(function (root) {
  "use strict";
  var S = root.BreathSim;
  function fix(x, d) { return Number(x).toFixed(d); }

  // phrenic presets, grouped for menus.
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
  var EX = root.PhrenicExtraDomains;
  if (EX) {
    Object.assign(S.PRESETS, EX.PRESETS);
    Object.assign(S.SHARED_DEFAULTS, EX.SHARED_DEFAULTS);
    BREATHING = BREATHING.concat(EX.PRESET_GROUPS);
  }
  var LONG_PRESETS = { cheyne_stokes: true, obstructive_apnoea: true };
  var AIRWAY = ["resistance_cmh2o_s_l", "rohrer_k2", "compliance_l_cmh2o", "exp_resistance_ratio",
    "volume_resistance_slope", "braking_tau_s", "ventilation_heterogeneity"];
  var PRESET_NARROWING = { quiet_rest: 0, seated_rest: 0, mild_bronchoconstriction: 0.5, moderate_bronchoconstriction: 1 };
  // Choosing a preset resets breathing and heart settings first, so presets don't inherit each other's values.
  var DEFAULT_BREATH = { rate_bpm: 14, vt_l: 0.5, rate_sd_bpm: 2.0, vt_cv: 0.12, duty_cycle: 0.4, effort_mode: "vt",
    heart_rate_bpm: 68, rsa_amp_bpm: 3.0, mayer_amp_bpm: 2.5, qrs_mod_depth: 0.2,
    ppg_pwa_scale: 1.0, arterial_stiffness: 1.0, baroreflex_gain_bpm_per_mmhg: 0.0, symp_vasoconstriction_gain: 0.0,
    chemo_gain: 0.0, chemo_delay_s: 4.0, chemo_tau_s: 18.0, metabolic_scale: 1.0 };
  // Sensor settings for the live engine when a workspace does not expose them.
  var LIVE_BASE = { model: "mechanics", fs: 100, seed: 1, sigh_scale: 2.2, hold_len: 6, hold_phase: "peak",
    ac_highpass_hz: 0.05, belt_clip_quantile: null, mri_tr_s: 1.5, mri_shots_per_tr: 8, mri_pe_scale_mm_per_l: 1.2,
    mri_polarity: 1, noise_level: 0.01, capno_delay_s: 2.0, dead_space_l: 0.15, thermistor_tau_s: 0.70, peak_pmus_cmh2o: null,
    etco2_mmhg: 38.0, bp_sbp_mmhg: 119.0, bp_dbp_mmhg: 61.0, bp_mayer_mmhg: 0.67, bp_resp_dip_mmhg: 3.3,
    spo2_baseline_pct: 97.0, spo2_delay_s: 12.0 };

  function label(id) { for (var i = 0; i < BREATHING.length; i++) if (BREATHING[i][0] === id) return BREATHING[i][1]; return id; }
  function isPreset(id) { return !!S.PRESETS[id]; }
  function presetOptions() {
    var groups = ["Rest and posture", "Airways and lungs", "Sleep"];
    BREATHING.forEach(function (b) { if (groups.indexOf(b[2]) < 0) groups.push(b[2]); });
    return groups.map(function (g) {
      return '<optgroup label="' + g + '">' + BREATHING.filter(function (b) { return b[2] === g; })
        .map(function (b) { return '<option value="' + b[0] + '">' + b[1] + '</option>'; }).join("") + '</optgroup>';
    }).join("");
  }
  // Airway settings between quiet rest (0), the mild preset (0.5) and the moderate preset (1).
  function applyNarrowing(target, n) {
    var q = S.PRESETS.quiet_rest, m = S.PRESETS.mild_bronchoconstriction, o = S.PRESETS.moderate_bronchoconstriction;
    var a = n <= 0.5 ? q : m, b = n <= 0.5 ? m : o, f = n <= 0.5 ? n / 0.5 : (n - 0.5) / 0.5;
    AIRWAY.forEach(function (k) { target[k] = +(a[k] + (b[k] - a[k]) * f).toFixed(4); });
    return target;
  }
  // Full live-engine settings for a preset, with optional overrides.
  function liveParams(id, over) {
    var p = Object.assign({}, LIVE_BASE, DEFAULT_BREATH, S.PRESETS[id], S.SHARED_DEFAULTS[id] || {}, over || {});
    p.preset = id;
    return p;
  }

  // Recording problems: settings, the recordings that show the problem, and an event to add.
  var PROBLEMS = [
    ["clip", "Belt clipping on a sigh", { belt_clip: 0.97 }, ["flow", "bands", "belt"], "sigh"],
    ["hold", "Breath hold on every monitor", { hold_phase: "peak", hold_len: 6 }, ["flow", "bands", "belt", "capno", "imped", "ecg"], "hold"],
    ["loose", "Loose belt strap", {}, ["bands", "belt"], "loose"],
    ["aliasing", "Slow MRI sampling (TR 2 s, 22 breaths/min)", { rate_bpm: 22, mri_tr_s: 2.0, mri_shots_per_tr: 8 }, ["flow", "mri"], null],
    ["capdelay", "Capnograph sampling-line delay", { capno_delay_s: 3.0 }, ["flow", "capno"], null]
  ];

  // Lab controls. show(state, lungModel, live) decides visibility.
  var GROUPS = [
    { id: "breathing", title: "Breathing", open: true },
    { id: "asthma", title: "Asthma" },
    { id: "recording", title: "Hardware and artefacts" },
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
  function ratio(v) { return "\u00d7" + fix(v, 2); }
  var HET_TIP = "Two lung regions, one narrowed more than the other. The narrowed region empties last, which tilts the top of each capnogram breath upwards (the shark-fin shape).";

  var CONTROLS = [
    { k: "rate_bpm", g: "breathing", simple: true, label: "Breathing rate", min: 6, max: 30, step: 0.5, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "vt_l", g: "breathing", simple: true, label: "Breath depth (tidal volume)", min: 0.2, max: 1.2, step: 0.01, fmt: function (v) { return fix(v, 2) + " L"; },
      show: function (s, m) { return !m || s.effort_mode === "vt"; } },
    { k: "peak_pmus_cmh2o", g: "breathing", simple: true, label: "Peak breathing muscle effort", min: 1, max: 30, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O"; },
      show: function (s, m) { return m && s.effort_mode === "pmus"; } },
    { k: "resistance_cmh2o_s_l", g: "breathing", simple: true, mechOnly: true, airway: true, label: "Airway resistance", min: 1, max: 20, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O\u00b7s/L"; } },
    { k: "rc_ab_lag_s", g: "breathing", label: "Chest\u2013abdomen timing", min: -0.5, max: 0.5, step: 0.01, fmt: lagText },

    { k: "asthma", g: "asthma", mechOnly: true, kind: "check", label: "Narrowed airways, as in asthma", plainOnly: true,
      tip: "Narrowed airways resist flow, most of all when breathing out. Breathing out slows, expiratory flow peaks earlier and air is left in the lungs at the end of each breath." },
    { k: "narrowing", g: "asthma", mechOnly: true, kind: "narrowing", label: "How narrow the airways are", min: 0, max: 1, step: 0.01,
      plainOnly: true, tip: "Halfway matches the mild preset; the far end matches the moderate preset.", show: function (s) { return s.asthma; } },

    { k: "belt_clip", g: "recording", label: "AC belt clipping", min: 0.8, max: 1, step: 0.01, param: "belt_clip_quantile",
      fmt: function (v) { return v >= 0.999 ? "off" : "top " + Math.round((1 - v) * 100) + "% clipped"; } },
    { k: "ac_highpass_hz", g: "recording", label: "Belt drift back to baseline", min: 0, max: 0.3, step: 0.005, fmt: function (v) { return v === 0 ? "off" : fix(v, 3) + " Hz"; } },
    { k: "mri_tr_s", g: "recording", label: "MRI TR (time per volume)", min: 0.5, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "noise_level", g: "recording", label: "Sensor noise", min: 0, max: 0.05, step: 0.001, fmt: function (v) { return fix(v, 3); } },
    { k: "fs", g: "recording", label: "Sampling rate", min: 50, max: 200, step: 10, fmt: function (v) { return v + " Hz"; } },

    { k: "effort_mode", g: "effort", mechOnly: true, kind: "radio", label: "Breath size is set by", param: "vt_l or peak_pmus_cmh2o",
      options: [["vt", "target depth"], ["pmus", "muscle effort"]] },
    { k: "duty_cycle", g: "effort", label: "Share of each breath spent breathing in", min: 0.25, max: 0.6, step: 0.01, fmt: function (v) { return fix(v, 2); } },
    { k: "braking_tau_s", g: "effort", mechOnly: true, airway: true, label: "Muscle relaxation after breathing in", min: 0, max: 0.8, step: 0.01, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "inh_pause_s", g: "effort", label: "Pause after breathing in", min: 0, max: 1, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; }, show: function (s, m) { return !m; } },
    { k: "exp_pause_s", g: "effort", label: "Pause after breathing out", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; }, show: function (s, m) { return !m; } },

    { k: "ventilation_heterogeneity", g: "lungs", mechOnly: true, airway: true, label: "Uneven narrowing between lung regions", min: 0, max: 0.9, step: 0.01, fmt: function (v) { return fix(v, 2); }, tip: HET_TIP },
    { k: "rohrer_k2", g: "lungs", mechOnly: true, airway: true, label: "Extra resistance at high flow", min: 0, max: 6, step: 0.1, fmt: function (v) { return fix(v, 1) + " cmH\u2082O\u00b7s\u00b2/L\u00b2"; } },
    { k: "compliance_l_cmh2o", g: "lungs", mechOnly: true, airway: true, label: "Lung and chest stretchiness (compliance)", min: 0.03, max: 0.2, step: 0.002, fmt: function (v) { return fix(v, 3) + " L/cmH\u2082O"; } },
    { k: "exp_resistance_ratio", g: "lungs", mechOnly: true, airway: true, label: "Extra resistance when breathing out", min: 1, max: 2.5, step: 0.05, fmt: ratio },
    { k: "volume_resistance_slope", g: "lungs", mechOnly: true, airway: true, label: "Narrowing late in breathing out", min: 0, max: 4, step: 0.05, fmt: function (v) { return fix(v, 2); } },

    { k: "rc_fraction", g: "chest", label: "Chest share of each breath", min: 0.2, max: 0.8, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },

    { k: "rate_sd_bpm", g: "variability", label: "Variation in rate", min: 0, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " /min"; } },
    { k: "vt_cv", g: "variability", label: "Variation in depth", min: 0, max: 0.3, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "ar1_phi", g: "variability", mechOnly: true, label: "Similarity of neighbouring breaths", min: 0, max: 0.9, step: 0.01, fmt: function (v) { return fix(v, 2); } },
    { k: "drift_amp_frac", g: "variability", mechOnly: true, label: "Slow drift over a minute or so", min: 0, max: 0.2, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "seed", g: "variability", kind: "button", label: "New random breaths", param: "seed" },

    { k: "sigh_scale", g: "events", label: "Sigh depth", min: 1, max: 3.5, step: 0.05, fmt: ratio },
    { k: "post_sigh_pause_s", g: "events", mechOnly: true, label: "Extra pause after a sigh", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "post_sigh_scale", g: "events", mechOnly: true, label: "Depth of the breath after a sigh", min: 0.5, max: 1, step: 0.01, fmt: ratio },
    { k: "hold_len", g: "events", label: "Breath hold length", min: 2, max: 10, step: 0.5, param: "hold_intervals_s", fmt: function (v) { return fix(v, 1) + " s"; } },
    { k: "hold_phase", g: "events", kind: "radio", label: "Hold the breath", options: [["peak", "after breathing in"], ["trough", "after breathing out"]] },

    { k: "heart_rate_bpm", g: "heart", label: "Heart rate", min: 45, max: 110, step: 1, fmt: function (v) { return v + " /min"; } },
    { k: "rsa_amp_bpm", g: "heart", label: "Heart rate swing with each breath", min: 0, max: 15, step: 0.5, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "mayer_amp_bpm", g: "heart", label: "Slow blood pressure waves (about 10 s)", min: 0, max: 6, step: 0.1, fmt: function (v) { return fix(v, 1) + " /min"; } },
    { k: "qrs_mod_depth", g: "heart", label: "Change in ECG beat height with breathing", min: 0, max: 0.5, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "arterial_stiffness", g: "heart", label: "Arterial stiffness", min: 0.6, max: 2.2, step: 0.05, fmt: ratio,
      tip: "Stiffer arteries widen arterial pulse pressure, shorten pulse transit time, and return the reflected PPG wave earlier." },
    { k: "baroreflex_gain_bpm_per_mmhg", g: "heart", label: "Baroreflex gain (MAP to HR)", min: 0, max: 2.0, step: 0.1, fmt: function (v) { return v === 0 ? "off" : fix(v, 1) + " bpm/mmHg"; },
      tip: "Closed-loop arterial baroreflex: raised mean arterial pressure slows heart rate after a 1.75 s reflex lag." },
    { k: "symp_vasoconstriction_gain", g: "heart", label: "CO₂ vasoconstriction gain", min: 0, max: 0.10, step: 0.01, fmt: function (v) { return v === 0 ? "off" : fix(v, 2) + " /mmHg"; },
      tip: "Hypercapnia recruits peripheral vascular tone over ~4 s, raising MAP and damping finger PPG pulse height." },

    { k: "periodic_cycle_s", g: "sleep", mechOnly: true, label: "Cheyne\u2013Stokes cycle length", min: 0, max: 90, step: 1,
      fmt: function (v) { return v === 0 ? "off" : v + " s"; }, tip: "Breathing waxes and wanes over this cycle, with a pause in each. A prescribed pattern, not a model of blood-gas control." },
    { k: "periodic_apnoea_frac", g: "sleep", mechOnly: true, label: "Share of each cycle without breathing", min: 0, max: 0.85, step: 0.01, fmt: function (v) { return Math.round(v * 100) + "%"; } },
    { k: "obstructive_period_s", g: "sleep", mechOnly: true, label: "Time between obstructive apnoeas", min: 0, max: 120, step: 1,
      fmt: function (v) { return v === 0 ? "off" : v + " s"; }, tip: "The airway closes while breathing efforts continue: no airflow, chest and abdomen move in opposite directions, efforts grow, then two recovery breaths." },
    { k: "obstructive_duration_s", g: "sleep", mechOnly: true, label: "Obstructive apnoea length", min: 4, max: 30, step: 1, fmt: function (v) { return v + " s"; } },
    { k: "capno_delay_s", g: "gas", label: "Capnograph sampling delay", min: 0, max: 5, step: 0.1, fmt: function (v) { return fix(v, 1) + " s"; },
      tip: "Time for gas to travel down a sidestream sampling line; 0 for a mainstream sensor at the mouth." },
    { k: "dead_space_l", g: "gas", label: "Airway dead space", min: 0.05, max: 0.3, step: 0.005, fmt: function (v) { return fix(v, 3) + " L"; } },
    { k: "thermistor_tau_s", g: "gas", label: "Thermistor response time", min: 0, max: 2, step: 0.05, fmt: function (v) { return fix(v, 2) + " s"; } },
    { k: "chemo_gain", g: "gas", mechOnly: true, label: "CO₂ chemoreflex gain", min: 0, max: 0.15, step: 0.01, fmt: function (v) { return v === 0 ? "off" : fix(v, 2) + " /mmHg"; },
      tip: "Closed-loop chemoreflex: delayed arterial PaCO₂ rises feed back to increase inspiratory muscle drive." },
    { k: "chemo_delay_s", g: "gas", mechOnly: true, label: "Chemoreflex transport delay", min: 2, max: 14, step: 0.5, fmt: function (v) { return fix(v, 1) + " s"; },
      show: function (s) { return s.chemo_gain > 0; } },
    { k: "mri_shots_per_tr", g: "mri", label: "Samples within each volume", min: 1, max: 16, step: 1, fmt: function (v) { return String(v); } },
    { k: "mri_pe_scale_mm_per_l", g: "mri", label: "Head shift per litre of air", min: 0.2, max: 3, step: 0.05, fmt: function (v) { return fix(v, 2) + " mm/L"; } },
    { k: "mri_polarity", g: "mri", kind: "radio", label: "Sign of the shift", options: [[1, "positive"], [-1, "negative"]] },

    { k: "model", g: "run", kind: "radio", label: "Breathing engine", options: [["mechanics", "lung model"], ["analytic", "simple waveform"]], show: function (s, m, live) { return !live; } },
    { k: "duration_s", g: "run", label: "Snapshot length", min: 15, max: 90, step: 5, fmt: function (v) { return v + " s"; }, show: function (s, m, live) { return !live; } }
  ];

  // Real-world recording sets, used unchanged by Explore and Lab.
  var MONTAGES = {
    pulmonary: { label: "Pulmonary / Asthma", short: "Pulmonary", keys: ["flow", "capno"], hidden: ["volume", "effort"] },
    sleep: { label: "Sleep lab (PSG)", short: "Sleep PSG", keys: ["pressure", "therm", "bands", "spo2"], hidden: ["flow", "volume"] },
    mri: { label: "MRI scanner", short: "MRI scanner", keys: ["belt", "mri", "bold"], hidden: ["flow", "volume"] },
    bedside: { label: "Bedside / Anaesthesia", short: "Bedside", keys: ["capno", "bp", "spo2", "ecg"], hidden: ["flow", "volume"] },
    wearables: { label: "Wearables / Ageing", short: "Wearables", keys: ["ecg", "ppg", "spo2"], hidden: ["flow", "volume"] },
    exercise: { label: "Exercise / CPET", short: "Exercise", keys: ["flow", "capno", "ecg"], hidden: ["volume", "effort"] }
  };

  root.PhrenicCatalog = {
    MONTAGES: MONTAGES, BREATHING: BREATHING, LONG_PRESETS: LONG_PRESETS, AIRWAY: AIRWAY, PRESET_NARROWING: PRESET_NARROWING,
    DEFAULT_BREATH: DEFAULT_BREATH, LIVE_BASE: LIVE_BASE, PROBLEMS: PROBLEMS, GROUPS: GROUPS, CONTROLS: CONTROLS,
    label: label, isPreset: isPreset, presetOptions: presetOptions, applyNarrowing: applyNarrowing, liveParams: liveParams
  };
})(window);
