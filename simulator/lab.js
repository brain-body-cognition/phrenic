/* Lab workspace: parameters on the left, the shared 3D stage with sensor pins in the middle,
   synchronised recordings on the right. Live runs stream.js sample by sample; Snapshot runs
   sim.js once and matches the Python call. */
(function () {
  "use strict";
  var S = window.BreathSim, Live = window.BreathLive, C = window.PhrenicCatalog, LP = window.PhrenicLabPlots, App = window.Phrenic;
  function $(id) { return document.getElementById(id); }
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function r1(x) { return Math.round(x * 10) / 10; }
  function find(list, id) { for (var i = 0; i < list.length; i++) if (list[i][0] === id) return list[i]; return null; }

  var state = Object.assign({
    view: "live", disp: "standard", rtab: "loops", paused: false, mode: "simple", names: "plain", model: "mechanics", preset: "quiet_rest", activePreset: "quiet_rest", problem: "",
    asthma: false, narrowing: 0, narrowingPos: 0, effort_mode: "vt", peak_pmus_cmh2o: 6,
    duration_s: 30, fs: 100, seed: 1,
    rate_bpm: 14, rate_sd_bpm: 2.0, duty_cycle: 0.4, inh_pause_s: 0.15, exp_pause_s: 0.4, vt_l: 0.5, vt_cv: 0.12,
    sighs: [6.6], holds: [], swallows: [], looses: [], obstructions: [], tool: "sigh",
    sigh_scale: 2.2, hold_len: 6, hold_phase: "peak",
    ac_highpass_hz: 0.05, belt_clip: 1, noise_level: 0.01,
    capno_delay_s: 2.0, dead_space_l: 0.15, thermistor_tau_s: 0.70,
    etco2_mmhg: 38.0, chemo_gain: 0.0, chemo_delay_s: 4.0, chemo_tau_s: 18.0, metabolic_scale: 1.0,
    speed: 1, span: 30, viewStart: 0,
    mri_tr_s: 1.5, mri_shots_per_tr: 8, mri_pe_scale_mm_per_l: 1.2, mri_polarity: 1,
    heart_rate_bpm: 68, rsa_amp_bpm: 3.0, mayer_amp_bpm: 2.5, qrs_mod_depth: 0.2,
    ppg_pwa_scale: 1.0, arterial_stiffness: 1.0, baroreflex_gain_bpm_per_mmhg: 0.0, symp_vasoconstriction_gain: 0.0,
    bp_sbp_mmhg: 119.0, bp_dbp_mmhg: 61.0, bp_mayer_mmhg: 0.67, bp_resp_dip_mmhg: 3.3,
    spo2_baseline_pct: 97.0, spo2_delay_s: 12.0,
    overlay: true, ciBands: false, pin: null, hoverPin: null,
    order: ["flow", "bands", "belt", "capno", "ecg", "bp", "spo2", "effort", "mri", "pressure", "therm", "bandsum", "ppg", "imped", "megAp", "megPitch", "bold"],
    shown: { flow: true, bands: true, belt: true, capno: true, ecg: true, bp: false, spo2: false, effort: false, mri: false, pressure: false, therm: false, bandsum: false,
      ppg: false, imped: false, megAp: false, megPitch: false, bold: false }
  }, S.PRESETS.quiet_rest);

  function live() { return state.view === "live"; }
  function mech() { return live() || state.model === "mechanics"; }
  function available(k) { return k !== "effort" || mech(); }
  function shownKeys() { return state.order.filter(function (k) { return state.shown[k] && available(k); }); }

  // Sensor pins on the 3D stage; each lights up the recordings it produces.
  var PINS = [
    { id: "air", label: "Trachea", tone: "air", at: "trachea", side: "right", dy: -12, strips: ["flow", "pressure", "therm", "capno"] },
    { id: "phrenic", label: "Phrenic nerve", sub: "drive", tone: "drive", at: "phrenicR", side: "left", dy: -24, strips: ["effort"] },
    { id: "heart", label: "Heart", tone: "heart", at: "heart", side: "right", dy: 22, strips: ["ecg", "ppg", "bp"] },
    { id: "chest", label: "Chest wall", tone: "belt", at: "chest", side: "left", strips: ["bands", "bandsum", "belt", "imped", "mri", "megAp", "megPitch"] },
    { id: "lung", label: "Lung / CO₂", tone: "co2", at: "bronchi_l", side: "right", strips: ["bold", "spo2"] }
  ];
  var pinSignature = "";
  function syncPins(force) {
    var keys = shownKeys(), signature = keys.join(",");
    if (!force && pinSignature === signature) return;
    pinSignature = signature;
    var pins = PINS.filter(function (p) { return p.strips.some(function (k) { return keys.indexOf(k) >= 0; }); });
    if (!pins.some(function (p) { return p.id === state.pin; })) state.pin = null;
    state.hoverPin = null;
    App.stage.setCallouts(pins, onPin);
    App.stage.highlight(pinTone());
    if (App.stage.setSensors) App.stage.setSensors(keys, { scene: "lab", revealHidden: true });
    document.querySelectorAll("#labMontages button").forEach(function (b) {
      if (b.dataset.montage === "all") {
        var avail = state.order.filter(available);
        b.setAttribute("aria-pressed", String(avail.length > 0 && avail.every(function (k) { return state.shown[k]; })));
      } else {
        var want = C.MONTAGES[b.dataset.montage].keys;
        b.setAttribute("aria-pressed", String(keys.length === want.length && want.every(function (k) { return keys.indexOf(k) >= 0; })));
      }
    });
  }
  function pinById(id) { for (var i = 0; i < PINS.length; i++) if (PINS[i].id === id) return PINS[i]; return null; }
  function highlightKeys() {
    var p = pinById(state.hoverPin || state.pin), out = {};
    if (p) p.strips.forEach(function (k) { out[k] = true; });
    return out;
  }

  // ------------------------------------------------------------------
  // State changes
  // ------------------------------------------------------------------
  function setValue(c, v) {
    if (c.k === "asthma") {
      var n = v ? (state.narrowing > 0 ? state.narrowing : 0.5) : 0;
      state.asthma = v; state.narrowing = n; state.narrowingPos = n; C.applyNarrowing(state, n); state.activePreset = null;
    } else if (c.kind === "narrowing") {
      state.narrowing = v; state.narrowingPos = v; C.applyNarrowing(state, v); state.activePreset = null;
    } else {
      state[c.k] = v;
      if (c.airway) state.narrowing = null;
      if (S.MECH_KEYS.indexOf(c.k) >= 0 || C.DEFAULT_BREATH[c.k] !== undefined) state.activePreset = null;
    }
    if (c.k === "effort_mode" && v === "pmus" && lastSim && lastSim.basePmax) state.peak_pmus_cmh2o = +lastSim.basePmax.toFixed(1);
    if (c.k === "model") renderStripList();
  }

  function choosePreset(id) {
    state.model = "mechanics"; state.preset = id; state.activePreset = id;
    Object.assign(state, C.DEFAULT_BREATH, S.PRESETS[id], S.SHARED_DEFAULTS[id] || {});
    var nar = C.PRESET_NARROWING[id];
    state.narrowing = nar === undefined ? 0 : nar; state.narrowingPos = state.narrowing;
    state.asthma = state.narrowing > 0;
    // The sleep patterns repeat every 40-50 s, so show a longer stretch.
    if (C.LONG_PRESETS[id]) { state.duration_s = Math.max(state.duration_s, 90); state.span = 90; liveRanges = {}; }
    renderControls(); renderStripList(); syncZoom(); schedule(); App.updateHash();
  }

  // Settings the recording problems change, restored before the next problem is applied.
  var PROBLEM_DEFAULTS = { belt_clip: 1, capno_delay_s: 2.0, mri_tr_s: 1.5, mri_shots_per_tr: 8 };
  function chooseProblem(id) {
    var prev = find(C.PROBLEMS, state.problem), pr = find(C.PROBLEMS, id);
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
  var openGroups = {}, controlEls = [];
  C.GROUPS.forEach(function (g) { openGroups[g.id] = !!g.open; });

  function makeControl(c) {
    var div = document.createElement("div");
    div.className = "ctrl";
    // One name per control: the plain label or the phrenic parameter, with the other on hover.
    var paramText = c.param || c.k, code = state.names === "code" && !c.plainOnly;
    var name = code ? '<span class="pname">' + paramText + '</span>' : c.label;
    var tip = ' title="' + (c.plainOnly ? c.tip : (code ? c.label : paramText) + (c.tip ? ". " + c.tip : "")) + '"';
    if (c.kind === "check") {
      div.innerHTML = '<label' + tip + '><input type="checkbox"> ' + name + '</label>';
      var cb = div.querySelector("input");
      cb.addEventListener("change", function () { setValue(c, cb.checked); refresh(); });
      controlEls.push({ c: c, div: div, input: cb });
    } else if (c.kind === "radio") {
      var group = "r_" + c.k, opts = c.options.map(function (o) {
        return '<label><input type="radio" name="' + group + '" value="' + o[0] + '"> ' + o[1] + '</label>';
      }).join("");
      div.innerHTML = '<div class="row"><span' + tip + '>' + name + '</span></div><div class="opts">' + opts + '</div>';
      var radios = div.querySelectorAll("input");
      radios.forEach(function (r) {
        r.addEventListener("change", function () { setValue(c, typeof c.options[0][0] === "number" ? Number(r.value) : r.value); refresh(); });
      });
      controlEls.push({ c: c, div: div, radios: radios });
    } else if (c.kind === "button") {
      div.innerHTML = '<button type="button" class="btn"' + tip + '>' + c.label + '</button>';
      div.querySelector("button").addEventListener("click", function () { state.seed = state.seed % 9999 + 1; refresh(); });
      controlEls.push({ c: c, div: div, button: true });
    } else {
      var id = "c_" + c.k + "_" + c.g;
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
    C.GROUPS.forEach(function (g) {
      var items = C.CONTROLS.filter(function (c) { return c.g === g.id && (state.mode === "advanced" || c.simple); });
      if (!items.length) return;
      var wrap = document.createElement("details");
      wrap.open = openGroups[g.id];
      wrap.className = "group";
      wrap.innerHTML = "<summary>" + g.title + "</summary>";
      wrap.addEventListener("toggle", function () { openGroups[g.id] = wrap.open; });
      items.forEach(function (c) { wrap.appendChild(makeControl(c)); });
      box.appendChild(wrap);
    });
    document.querySelectorAll("#labMode [data-mode]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.mode === state.mode)); });
    $("labAside").dataset.mode = state.mode;
    document.querySelectorAll("[data-names]").forEach(function (b) { b.classList.toggle("active", b.dataset.names === state.names); });
    syncControls();
  }

  function syncControls() {
    controlEls.forEach(function (e) {
      var c = e.c, visible = (!c.show || c.show(state, mech(), live())) && !(c.mechOnly && !mech());
      e.div.style.display = visible ? "" : "none";
      if (e.input && e.input.type === "checkbox") e.input.checked = !!state[c.k];
      else if (e.radios) e.radios.forEach(function (r) { r.checked = String(state[c.k]) === r.value; });
      else if (e.button) return;
      else if (c.kind === "narrowing") {
        e.input.value = state.narrowingPos;
        var n = state.narrowing;
        e.val.textContent = n === null ? "custom" : n === 0 ? "none" : n === 0.5 ? "mild" : n === 1 ? "moderate" : Math.round(n * 100) + "%";
      } else {
        e.input.value = state[c.k];
        e.val.textContent = c.fmt ? c.fmt(state[c.k]) : state[c.k];
      }
    });
    $("breathingSel").value = state.activePreset && mech() ? state.activePreset : "custom";
    $("problemSel").value = state.problem;
    $("overlay").checked = state.overlay;
    if ($("ciBands")) $("ciBands").checked = state.ciBands;
    App.fill($("controlGroups"));
    syncEvents();
  }

  function refresh() { syncControls(); schedule(); }

  // ------------------------------------------------------------------
  // Events: in Live the buttons add the event to the next breath; in Snapshot they choose
  // what a click on the recordings places.
  // ------------------------------------------------------------------
  function holdText() { return state.hold_len + " s breath hold"; }
  var TOOLS = [["sigh", "Sigh"], ["hold", "Breath hold"], ["co2step", "Inhaled CO₂"], ["swallow", "Swallow"], ["obstruct", "Obstructive apnoea"], ["loose", "Loose strap"]];

  function renderEvents() {
    var box = $("events");
    box.innerHTML = '<p class="note">' + (live() ? "Add to the next breath:" : "Click the recordings to place, click an event to remove:") + '</p>' +
      TOOLS.map(function (t) { return '<button type="button" class="chip-btn" data-ev="' + t[0] + '">' + (t[0] === "hold" ? holdText() : t[1]) + '</button>'; }).join("") +
      (live() ? "" : '<button type="button" class="linkbtn" id="evClear">Clear all</button>');
    box.querySelectorAll("[data-ev]").forEach(function (b) {
      b.addEventListener("click", function () {
        if (live()) { if (stream) { stream.trigger(b.dataset.ev); if (state.paused) togglePause(); } }
        else { state.tool = b.dataset.ev; syncEvents(); }
      });
    });
    if ($("evClear")) $("evClear").addEventListener("click", function () { state.sighs = []; state.holds = []; state.swallows = []; state.looses = []; state.obstructions = []; schedule(); });
    document.querySelectorAll("#labView [data-view]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.view === state.view)); });
    $("pause").hidden = !live();
    $("speedSel").hidden = !live();
    $("strips").style.cursor = live() ? "default" : "crosshair";
    syncEvents();
  }

  function syncEvents() {
    $("pause").textContent = state.paused ? "Resume" : "Pause";
    $("speedSel").value = String(state.speed);
    if (!mech() && (state.tool === "swallow" || state.tool === "obstruct")) state.tool = "sigh";
    document.querySelectorAll("#events [data-ev]").forEach(function (b) {
      if (b.dataset.ev === "hold") b.textContent = holdText();
      b.setAttribute("aria-pressed", String(!live() && b.dataset.ev === state.tool));
      b.disabled = !live() && (b.dataset.ev === "swallow" || b.dataset.ev === "obstruct") && !mech();
    });
  }

  // Snapshot: place the chosen event at time t, or remove an event already there.
  function placeEvent(t) {
    t = Math.round(t * 10) / 10;
    var saved = JSON.stringify([state.sighs, state.holds, state.swallows, state.looses, state.obstructions]), d = state.duration_s, removed = false;
    function drop(list, hit) { for (var i = 0; i < list.length; i++) if (hit(list[i])) { list.splice(i, 1); removed = true; return; } }
    function inSpan(h) { return t >= h[0] - 0.3 && t <= h[0] + h[1] + 0.3; }
    drop(state.holds, inSpan);
    if (!removed) drop(state.obstructions, inSpan);
    if (!removed) drop(state.looses, inSpan);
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

  function setView(v) {
    if (v === state.view) return;
    state.view = v;
    liveRanges = {};
    if (live()) startLive(); else stopLive();
    renderEvents(); renderControls(); renderStripList(); syncZoom(); schedule(); App.updateHash();
  }

  function togglePause() { state.paused = !state.paused; lastTs = null; syncEvents(); }

  // ------------------------------------------------------------------
  // Recordings list
  // ------------------------------------------------------------------
  function renderStripList() {
    var ul = $("stripList");
    ul.innerHTML = "";
    state.order.forEach(function (k, i) {
      var li = document.createElement("li"), st = LP.STRIPS[k];
      if (!available(k)) li.className = "na";
      var col = LP.colour(k);
      li.innerHTML = '<label><i class="sw" style="background:' + col + '"></i><input type="checkbox" style="accent-color:' + col + '"> ' + st.name + (available(k) ? "" : " (lung model only)") + '</label>' +
        '<button type="button" aria-label="Move ' + st.name + ' up">\u2191</button><button type="button" aria-label="Move ' + st.name + ' down">\u2193</button>';
      var cb = li.querySelector("input"), btns = li.querySelectorAll("button");
      cb.checked = !!state.shown[k];
      cb.disabled = !available(k);
      btns[0].disabled = i === 0;
      btns[1].disabled = i === state.order.length - 1;
      cb.addEventListener("change", function () { state.shown[k] = cb.checked; schedule(); });
      btns[0].addEventListener("click", function () { move(i, -1); });
      btns[1].addEventListener("click", function () { move(i, 1); });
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
  // Simulation parameters and the Python call
  // ------------------------------------------------------------------
  function fittedEvents() {
    var d = state.duration_s;
    function byTime(a, b) { return (a[0] === undefined ? a : a[0]) - (b[0] === undefined ? b : b[0]); }
    function clipSpan(h, margin) { return [h[0], Math.min(h[1], r1(d - h[0] - margin))]; }
    return {
      sighs: state.sighs.filter(function (t) { return t < d; }).sort(byTime),
      swallows: state.swallows.filter(function (t) { return t < d; }).sort(byTime),
      obstructions: state.obstructions.filter(function (h) { return h[0] < d - 1; }).map(function (h) { return clipSpan(h, 0.5); }).sort(byTime),
      holds: state.holds.filter(function (h) { return h[0] < d - 1; }).map(function (h) { return clipSpan(h, 0.5); }).sort(byTime),
      looses: state.looses.filter(function (h) { return h[0] < d - 0.2; }).map(function (h) { return clipSpan(h, 0); }).sort(byTime)
    };
  }

  function sharedParams() {
    var s = state;
    return {
      fs: s.fs, seed: s.seed, rate_bpm: s.rate_bpm, rate_sd_bpm: s.rate_sd_bpm, duty_cycle: s.duty_cycle, vt_l: s.vt_l, vt_cv: s.vt_cv,
      sigh_scale: s.sigh_scale, ac_highpass_hz: s.ac_highpass_hz, belt_clip_quantile: s.belt_clip >= 0.999 ? null : s.belt_clip,
      mri_tr_s: s.mri_tr_s, mri_shots_per_tr: s.mri_shots_per_tr, mri_pe_scale_mm_per_l: s.mri_pe_scale_mm_per_l, mri_polarity: s.mri_polarity,
      heart_rate_bpm: s.heart_rate_bpm, rsa_amp_bpm: s.rsa_amp_bpm, mayer_amp_bpm: s.mayer_amp_bpm, qrs_mod_depth: s.qrs_mod_depth,
      ppg_pwa_scale: s.ppg_pwa_scale, arterial_stiffness: s.arterial_stiffness,
      baroreflex_gain_bpm_per_mmhg: s.baroreflex_gain_bpm_per_mmhg, symp_vasoconstriction_gain: s.symp_vasoconstriction_gain,
      etco2_mmhg: s.etco2_mmhg, chemo_gain: s.chemo_gain, chemo_delay_s: s.chemo_delay_s, chemo_tau_s: s.chemo_tau_s,
      bp_sbp_mmhg: s.bp_sbp_mmhg, bp_dbp_mmhg: s.bp_dbp_mmhg, bp_mayer_mmhg: s.bp_mayer_mmhg, bp_resp_dip_mmhg: s.bp_resp_dip_mmhg,
      spo2_baseline_pct: s.spo2_baseline_pct, spo2_delay_s: s.spo2_delay_s, metabolic_scale: s.metabolic_scale,
      noise_level: s.noise_level, capno_delay_s: s.capno_delay_s, dead_space_l: s.dead_space_l, thermistor_tau_s: s.thermistor_tau_s
    };
  }
  // The live engine runs the lung model with every current setting; events come from the buttons.
  function liveParams() {
    var p = Object.assign(sharedParams(), { model: "mechanics", preset: state.preset || "quiet_rest", hold_len: state.hold_len, hold_phase: state.hold_phase,
      peak_pmus_cmh2o: state.effort_mode === "pmus" ? state.peak_pmus_cmh2o : null });
    S.MECH_KEYS.forEach(function (k) { p[k] = state[k]; });
    return p;
  }
  function simParams() {
    var s = state, ev = fittedEvents(), p = Object.assign(sharedParams(), {
      model: s.model, duration_s: s.duration_s, sigh_times_s: ev.sighs, hold_intervals_s: ev.holds, hold_phase: s.hold_phase,
      loose_intervals_s: ev.looses, ecg_fs: 500, rc_fraction: s.rc_fraction, rc_ab_lag_s: s.rc_ab_lag_s
    });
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

  function pyVal(v) {
    if (v === null) return "None";
    if (typeof v === "string") return '"' + v + '"';
    if (Array.isArray(v)) return v.length ? "(" + v.map(pyVal).join(", ") + (v.length === 1 ? ",)" : ")") : "()";
    return String(+(+v).toFixed(4));
  }
  function pythonCall() {
    var p = simParams(), m = mech(), keys = ["model"];
    if (m) keys.push("preset");
    keys = keys.concat(["duration_s", "fs", "seed", "rate_bpm", "rate_sd_bpm", "duty_cycle"]);
    if (m) keys = keys.concat([p.peak_pmus_cmh2o === null ? "vt_l" : "peak_pmus_cmh2o"], S.MECH_KEYS);
    else keys = keys.concat(["vt_l", "inh_pause_s", "exp_pause_s"]);
    keys = keys.concat(["vt_cv", "sigh_times_s", "sigh_scale", "hold_intervals_s", "hold_phase"]);
    if (m) keys.push("swallow_times_s", "obstructive_intervals_s");
    keys = keys.concat(["belt_clip_quantile", "ac_highpass_hz", "loose_intervals_s", "noise_level", "heart_rate_bpm", "rsa_amp_bpm",
      "mayer_amp_bpm", "qrs_mod_depth", "mri_tr_s", "mri_shots_per_tr", "mri_pe_scale_mm_per_l", "mri_polarity",
      "capno_delay_s", "dead_space_l", "thermistor_tau_s"]);
    if (p.arterial_stiffness !== 1) keys.push("arterial_stiffness");
    if (p.chemo_gain > 0) keys.push("chemo_gain", "chemo_delay_s");
    if (p.baroreflex_gain_bpm_per_mmhg > 0) keys.push("baroreflex_gain_bpm_per_mmhg");
    if (p.symp_vasoconstriction_gain > 0) keys.push("symp_vasoconstriction_gain");
    var extras = [];
    if (state.shown.bp) extras.push("    bp=True,");
    if (state.shown.spo2) extras.push("    spo2=True,");
    if (!m) keys = keys.filter(function (k) { return S.MECH_KEYS.indexOf(k) < 0; });
    return "from phrenic import simulate_respiration\n\nsim = simulate_respiration(\n" +
      keys.map(function (k) { return "    " + k + "=" + pyVal(p[k]) + ","; }).concat(extras).join("\n") + "\n)\n";
  }

  // ------------------------------------------------------------------
  // Drawing loop
  // ------------------------------------------------------------------
  var lastSim = null, pending = false, geom = null, active = false;
  var stream = null, liveClock = 0, lastTs = null, liveDirty = true, lastLower = 0, liveRanges = {};

  function schedule() {
    if (!active) return;
    syncPins(false);
    if (live()) { applyLiveSettings(); liveDirty = true; return; }
    if (pending) return;
    pending = true;
    requestAnimationFrame(function () { pending = false; render(); });
  }

  function startLive() {
    stream = new Live(liveParams());
    try { liveClock = 91; stream.advanceTo(liveClock); $("status").textContent = ""; }
    catch (err) { $("status").textContent = "These settings don\u2019t fit together: " + err.message + "."; }
    lastTs = null; liveDirty = true; liveRanges = {};
  }
  function stopLive() { stream = null; }
  function applyLiveSettings() {
    if (!stream) return;
    var p = liveParams();
    if (p.fs !== stream.fs || p.seed !== stream.seed) { startLive(); return; }
    stream.p = p;
  }
  function steadyRange(k, r) { return window.PhrenicPlot.steady(liveRanges, k, r); }

  function drawStrips(sim, t0, span) {
    var isMon = state.disp === "monitors" && !!window.PhrenicMonitors;
    $("strips").hidden = isMon;
    $("labMonitors").hidden = !isMon;
    if (isMon) {
      $("labCapnoInfo").hidden = true;
      window.PhrenicMonitors.drawLabBench($("labMonitors"), sim, t0, span, {
        keys: shownKeys(), steady: sim.live ? steadyRange : null,
        onHover: function (k) { App.stage.highlight(k ? LP.STRIPS[k].tone : pinTone()); },
        onAction: function (act, k) {
          var idx = state.order.indexOf(k); if (idx < 0) return;
          if (act === "hide") { state.shown[k] = false; renderStripList(); schedule(); return; }
          var dir = act === "up" ? -1 : 1, j = idx + dir;
          while (j >= 0 && j < state.order.length && !(state.shown[state.order[j]] && available(state.order[j]))) j += dir;
          if (j >= 0 && j < state.order.length) { var tmp = state.order[idx]; state.order[idx] = state.order[j]; state.order[j] = tmp; renderStripList(); schedule(); }
        }
      });
      return;
    }
    geom = LP.drawStrips($("strips"), sim, t0, span, { keys: shownKeys(), overlay: state.overlay, ciBands: state.ciBands, steady: sim.live ? steadyRange : null, highlight: highlightKeys() });
    var capnoInfo = $("labCapnoInfo"), row = geom ? geom.keys.indexOf("capno") : -1;
    capnoInfo.hidden = row < 0;
    if (row >= 0) {
      capnoInfo.style.top = (geom.top + row * geom.rowH + 5) + "px";
      capnoInfo.style.left = (geom.x0 - 56) + "px";
    }

  }

  function frame(ts) {
    if (!live() || !stream) return;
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
      if (state.rtab === "loops") LP.drawLoops($("fv"), $("km"), win, loops, liveRanges);
      var f = stream.anatomyFrame();
      if (f) { f.pmusPeak = stream.basePmax; App.stage.update(f); }
      if (ts - lastLower > 1000 || lastLower === 0) {
        lastLower = ts;
        var w60 = stream.window(60, 0.02);
        if (state.rtab === "spectral" && window.PhrenicSpectral) {
          window.PhrenicSpectral.drawSpectrogram($("labSpec"), w60, 60, { height: 196 });
          window.PhrenicSpectral.drawPolarPhase($("labPolar"), w60, { height: 210 });
        }
        LP.drawStats($("stats"), LP.breathStats(w60, w60.breaths));
        $("statsNote").textContent = "Medians of ordinary breaths in the last 60 s";
        $("pyCode").textContent = pythonCall();
      }
    } catch (err) {
      $("status").textContent = "These settings don\u2019t fit together: " + err.message + ".";
      state.paused = true; syncEvents();
    }
  }

  // Zoom steps for the time axis. Live keeps 90 s; a snapshot shows up to its length.
  var SPANS = [5, 10, 15, 20, 30, 45, 60, 90];
  function maxSpan() { return live() ? 90 : state.duration_s; }
  function shownSpan() { return Math.min(state.span, maxSpan()); }
  function snapshotT0() { state.viewStart = clamp(state.viewStart, 0, Math.max(0, state.duration_s - shownSpan())); return state.viewStart; }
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

  var snapInspectT = null;
  function render() {
    var sim;
    try { sim = S.simulate(simParams()); $("status").textContent = ""; }
    catch (err) { $("status").textContent = "These settings don\u2019t fit together: " + err.message + ". Try a shorter hold or a longer recording."; return; }
    lastSim = sim;
    var summary = S.breathSummary(sim);
    drawSnapshotStrips();
    if (state.rtab === "loops") LP.drawLoops($("fv"), $("km"), sim, summary, null);
    else if (window.PhrenicSpectral) {
      window.PhrenicSpectral.drawSpectrogram($("labSpec"), sim, state.duration_s, { height: 196 });
      window.PhrenicSpectral.drawPolarPhase($("labPolar"), sim, { height: 210 });
    }
    var rows = summary.breaths.map(function (b) {
      return { lo: Math.round(b.start * sim.fs), hi: Math.min(sim.n - 1, Math.round(b.end * sim.fs)), sigh: b.sigh,
        vt: b.vt, tptef: b.tptef, vee: b.vee, phase: b.phase, pmus: b.pmus };
    });
    LP.drawStats($("stats"), LP.breathStats(sim, rows));
    $("statsNote").textContent = "Medians of ordinary breaths in this " + state.duration_s + " s snapshot";
    App.stage.update(snapshotFrame(sim, snapInspectT));
    $("pyCode").textContent = pythonCall();
    syncZoom();
  }

  function snapshotFrame(sim, tQuery) {
    if (!sim || !sim.n) return null;
    var t = tQuery !== null && isFinite(tQuery) ? clamp(tQuery, 0, sim.params.duration_s) : snapshotT0() + shownSpan() * 0.35;
    var k = clamp(Math.round(t * sim.fs), 0, sim.n - 1), beatFlash = 0;
    (sim.beats || []).forEach(function (b) { var d = t - b; if (d >= 0 && d < 0.28) beatFlash = Math.max(beatFlash, Math.exp(-Math.pow((d - 0.05) / 0.065, 2))); });
    var vol = sim.volume[k];
    return {
      t: t, flow: sim.flow[k], vol: vol, vFast: sim.volFast ? sim.volFast[k] : 0.5 * vol, vSlow: sim.volSlow ? sim.volSlow[k] : 0.5 * vol,
      rc: sim.rc[k], ab: sim.ab[k], pmus: sim.pmus ? sim.pmus[k] : 0, pmusPeak: sim.basePmax,
      alv: sim.alveolar ? sim.alveolar[k] : -4 * sim.flow[k], closed: sim.closed ? !!sim.closed[k] : false,
      clipped: sim.clipped ? !!sim.clipped[k] : false, co2: sim.capno ? sim.capno[k] : 0, beatFlash: beatFlash,
      het: sim.params.ventilation_heterogeneity || 0, vMid: S.median(sim.volume)
    };
  }

  // ------------------------------------------------------------------
  // Pins and stage tools
  // ------------------------------------------------------------------
  function pinTone() { var p = pinById(state.pin); return p ? p.tone : null; }
  function onPin(kind, c) {
    if (kind === "enter") state.hoverPin = c.id;
    else if (kind === "leave") state.hoverPin = null;
    else {
      state.pin = state.pin === c.id ? null : c.id;
      if (state.pin) {
        var shown = c.strips.filter(function (k) { return state.shown[k] && available(k); });
        if (!shown.length) { c.strips.forEach(function (k) { if (available(k)) state.shown[k] = true; }); renderStripList(); }
        if (window.matchMedia("(max-width: 979px)").matches) $("strips").scrollIntoView({ behavior: "smooth", block: "start" });
      }
      App.stage.highlight(pinTone());
      PINS.forEach(function (p) { if (p.chipEl) p.chipEl.classList.toggle("active", p.id === state.pin); });
    }
    if (live()) liveDirty = true; else drawSnapshotStrips();
  }

  // ------------------------------------------------------------------
  // Wiring
  // ------------------------------------------------------------------
  $("breathingSel").innerHTML = C.presetOptions() + '<option value="custom" disabled>Custom settings</option>';
  $("problemSel").innerHTML = '<option value="">None</option>' + C.PROBLEMS.map(function (p) { return '<option value="' + p[0] + '">' + p[1] + '</option>'; }).join("");
  $("breathingSel").addEventListener("change", function (e) { choosePreset(e.target.value); });
  $("problemSel").addEventListener("change", function (e) { chooseProblem(e.target.value); });
  $("labMontages").innerHTML = Object.keys(C.MONTAGES).map(function (k) {
    return '<button type="button" data-montage="' + k + '" aria-pressed="false">' + C.MONTAGES[k].short + '</button>';
  }).join("") + '<button type="button" data-montage="all" aria-pressed="false">All sensors</button>';
  $("labMontages").addEventListener("click", function (e) {
    var b = e.target.closest("[data-montage]"); if (!b) return;
    if (b.dataset.montage === "all") {
      state.order.forEach(function (k) { state.shown[k] = available(k); });
    } else {
      var keys = C.MONTAGES[b.dataset.montage].keys;
      state.order.forEach(function (k) { state.shown[k] = keys.indexOf(k) >= 0; });
      state.order = keys.concat(state.order.filter(function (k) { return keys.indexOf(k) < 0; }));
    }
    state.overlay = false;
    renderStripList(); renderControls(); schedule();
  });
  var showAnatomy = true;
  function syncAnatomyPanel() {
    $("wsLab").classList.toggle("no-anatomy", !showAnatomy);
    $("labAnatBox").hidden = !showAnatomy;
    $("labAnatToggle").setAttribute("aria-pressed", String(showAnatomy));
    $("labAnatToggle").textContent = showAnatomy ? "Hide anatomy" : "Show anatomy";
    if (active) {
      if (showAnatomy) App.stage.resize();
      if (live()) liveDirty = true; else drawSnapshotStrips();
      if (!live() && lastSim) render();
    }
  }
  $("labAnatToggle").addEventListener("click", function () { showAnatomy = !showAnatomy; syncAnatomyPanel(); });
  syncAnatomyPanel();
  $("stripsAll").addEventListener("click", function () { state.order.forEach(function (k) { state.shown[k] = true; }); renderStripList(); schedule(); });
  $("stripsNone").addEventListener("click", function () { state.order.forEach(function (k) { state.shown[k] = false; }); renderStripList(); schedule(); });
  // Simple keeps the core breathing controls; Advanced opens every group.
  document.querySelectorAll("#labMode [data-mode]").forEach(function (b) {
    b.addEventListener("click", function () {
      state.mode = b.dataset.mode;
      C.GROUPS.forEach(function (g) { openGroups[g.id] = state.mode === "advanced" || !!g.open; });
      renderControls();
    });
  });
  document.querySelectorAll("[data-names]").forEach(function (b) { b.addEventListener("click", function () { state.names = b.dataset.names; renderControls(); }); });
  document.querySelectorAll("#labView [data-view]").forEach(function (b) { b.addEventListener("click", function () { setView(b.dataset.view); }); });
  function syncDisp() {
    document.querySelectorAll("#labDisp [data-disp]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.disp === state.disp)); });
    if ($("labCiWrap")) $("labCiWrap").hidden = state.disp === "monitors";
    if (active) { if (live()) liveDirty = true; else drawSnapshotStrips(); }
    App.updateHash();
  }
  function syncCi() {
    if ($("labCiToggle")) $("labCiToggle").setAttribute("aria-pressed", String(state.ciBands));
    if ($("ciBands")) $("ciBands").checked = state.ciBands;
    liveRanges = {};
    if (active) { if (live()) liveDirty = true; else drawSnapshotStrips(); }
    App.updateHash();
  }
  if ($("labCiToggle")) $("labCiToggle").addEventListener("click", function () { state.ciBands = !state.ciBands; syncCi(); });
  if ($("ciBands")) $("ciBands").addEventListener("change", function (e) { state.ciBands = e.target.checked; syncCi(); });
  document.querySelectorAll("#labDisp [data-disp]").forEach(function (b) {
    b.addEventListener("click", function () { state.disp = b.dataset.disp; syncDisp(); });
  });
  function syncRailTab() {
    document.querySelectorAll("#labRailTab [data-rtab]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.rtab === state.rtab)); });
    $("labLoopsPane").hidden = state.rtab !== "loops";
    $("labSpectralPane").hidden = state.rtab !== "spectral";
    lastLower = 0;
    if (active) { if (live()) liveDirty = true; else if (lastSim) render(); }
  }
  document.querySelectorAll("#labRailTab [data-rtab]").forEach(function (b) {
    b.addEventListener("click", function () { state.rtab = b.dataset.rtab; syncRailTab(); });
  });
  $("pause").addEventListener("click", togglePause);
  $("speedSel").addEventListener("change", function (e) { state.speed = Number(e.target.value); });
  $("zoomIn").addEventListener("click", function () { zoom(-1); });
  $("zoomOut").addEventListener("click", function () { zoom(1); });
  $("overlay").addEventListener("change", function (e) { state.overlay = e.target.checked; schedule(); });
  // Recordings canvas: Ctrl/Cmd + scroll zooms; in a snapshot, drag or scroll sideways to pan and
  // click to place or remove an event. Hovering a strip lights the matching anatomy.
  var cv = $("strips"), drag = null, wheelAcc = 0;
  function timeAt(clientX) { return geom.t0 + (clientX - cv.getBoundingClientRect().left - geom.x0) / (geom.x1 - geom.x0) * geom.span; }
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
    if (geom) {
      var row = Math.floor((e.clientY - cv.getBoundingClientRect().top - geom.top) / geom.rowH), key = geom.keys[row];
      App.stage.highlight(key ? LP.STRIPS[key].tone : pinTone());
    }
    if (!drag && !live() && lastSim && !lastSim.live && geom) { snapInspectT = timeAt(e.clientX); App.stage.update(snapshotFrame(lastSim, snapInspectT)); }
    if (!drag) return;
    var dx = e.clientX - drag.x;
    if (Math.abs(dx) > 4) drag.moved = true;
    if (drag.moved) { state.viewStart = drag.start - dx / (geom.x1 - geom.x0) * geom.span; drawSnapshotStrips(); }
  });
  cv.addEventListener("pointerleave", function () { App.stage.highlight(pinTone()); });
  cv.addEventListener("pointerup", function (e) {
    var d = drag;
    drag = null;
    if (!d || d.moved || !geom) return;
    var rect = cv.getBoundingClientRect(), x = e.clientX - rect.left, y = e.clientY - rect.top;
    if (x < geom.x0 || x > geom.x1 || y < geom.top || y > geom.bottom) return;
    placeEvent(timeAt(e.clientX));
  });
  cv.addEventListener("pointercancel", function () { drag = null; });
  $("copyPy").addEventListener("click", function () {
    var text = pythonCall(), status = $("copyStatus");
    function done(ok) { status.textContent = ok ? "Copied" : "Select the code and copy it"; setTimeout(function () { status.textContent = ""; }, 2500); }
    if (navigator.clipboard && window.isSecureContext) navigator.clipboard.writeText(text).then(function () { done(true); }, function () { done(false); });
    else done(false);
  });

  renderEvents(); renderControls(); renderStripList(); syncZoom();

  // Shared read/sync hook so Architecture feeds live directly from the active Lab settings.
  window.PhrenicLab = {
    liveParams: liveParams,
    choosePreset: choosePreset,
    setParams: function (updates) {
      Object.keys(updates || {}).forEach(function (k) {
        if (k === "belt_clip_quantile") state.belt_clip = updates[k] === null ? 1 : updates[k];
        else state[k] = updates[k];
      });
      state.activePreset = null;
      syncControls();
      if (live()) applyLiveSettings();
    },
    meta: function () {
      var pid = state.activePreset && mech() ? state.activePreset : "custom";
      var prb = state.problem ? find(C.PROBLEMS, state.problem) : null;
      var label = pid !== "custom" ? C.label(pid) : "Custom settings";
      if (prb) label += " + " + prb[1];
      return { activePreset: pid, preset: state.preset, problem: state.problem, label: label };
    }
  };

  App.register("lab", {
    title: "Lab",
    activate: function (params) {
      active = true;
      if (params.view === "snapshot" || params.view === "live") { if (params.view !== state.view) { state.view = params.view; renderEvents(); renderControls(); renderStripList(); syncZoom(); } }
      if (params.disp === "monitors" || params.disp === "standard") { state.disp = params.disp; syncDisp(); }
      if (params.ci === "1" || params.ci === "0") { state.ciBands = params.ci === "1"; syncCi(); }
      if (params.rtab === "spectral" || params.rtab === "loops") { state.rtab = params.rtab; syncRailTab(); }
      if (params.preset && C.isPreset(params.preset) && params.preset !== state.activePreset) choosePreset(params.preset);
      App.stage.defaultView();
      if (params.anat === "subject" || params.anat === "diagram" || params.anat === "jar") App.stage.setMode(params.anat);
      syncPins(true);
      lastTs = null; liveRanges = {}; lastLower = 0;
      if (live() && !stream) startLive();
      if (!live()) render();
      liveDirty = true;
    },
    deactivate: function () { active = false; App.stage.highlight(null); },
    frame: frame,
    resize: function () { liveRanges = {}; liveDirty = true; if (!live()) render(); },
    hash: function () {
      var h = {};
      if (state.view === "snapshot") h.view = "snapshot";
      if (state.disp === "monitors") h.disp = "monitors";
      if (state.ciBands) h.ci = 1;
      if (state.activePreset && state.activePreset !== "quiet_rest") h.preset = state.activePreset;
      return h;
    }
  });
})();
