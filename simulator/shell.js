/* Page shell: workspace tabs, URL hash, one animation loop and the shared 3D stage.
   Each workspace registers { activate(params), deactivate(), frame(ts), resize(), hash() }.
   The hash holds the workspace and its presets, e.g. #mode=compare&a=quiet_rest&b=air_trapping&layout=side. */
(function () {
  "use strict";
  var App = window.Phrenic = window.Phrenic || {}, spaces = {}, current = null;
  App.register = function (name, ws) { spaces[name] = ws; };
  // Range inputs show their filled share through the --fill custom property.
  App.fill = function (root) {
    (root || document).querySelectorAll('input[type="range"]').forEach(function (el) {
      el.style.setProperty("--fill", ((el.value - el.min) / (el.max - el.min) * 100).toFixed(1) + "%");
    });
  };

  // One non-modal, anchored information popover for plots and metrics.
  var INFO = {
    fv: ["Flow–volume loop", "Each breath traces airflow against lung volume. Inspiration is above zero. Obstruction produces slow expiratory flow and can leave volume above rest."],
    km: ["Chest–abdomen loop", "A Konno–Mead plot compares the abdomen and chest bands. A narrow diagonal suggests synchrony; an opposite slope indicates paradoxical movement."],
    capno: ["CO₂ capnogram", "Exhaled CO₂ normally rises from dead-space gas to an alveolar plateau. Uneven emptying can tilt the plateau upwards."],
    rate: ["Breathing rate", "Median number of ordinary (non-sigh) breaths per minute over the recent window."],
    cycleCv: ["Cycle duration CV", "Coefficient of variation (SD / mean, %) of total breath duration across ordinary breaths. Higher values mean less regular timing."],
    duty: ["Duty cycle", "Fraction of each breath spent inhaling (Ti / Ttot). Values around 0.40 reflect a shorter inhalation than exhalation."],
    pause: ["End-expiratory pause", "Time spent near zero airflow at the end of exhalation before the next breath starts."],
    vt: ["Tidal volume", "Median volume of air inhaled on each ordinary breath, in litres."],
    ve: ["Minute ventilation", "Total air moved per minute (tidal volume multiplied by breathing rate, in L/min)."],
    vtCv: ["Depth variability", "Coefficient of variation (SD / mean, %) of tidal volume across ordinary breaths."],
    flat: ["Expiratory flatness", "Mean expiratory flow divided by peak expiratory flow (Qmean / Qpeak). Higher values reflect a flatter, more sustained exhalation."],
    phase: ["Chest–abdomen phase", "Phase angle between ribcage and abdomen motion in degrees. Near 0° indicates synchronous motion; near ±180° indicates paradoxical motion."],
    etco2: ["End-tidal CO₂", "Peak CO₂ partial pressure reached at the end of exhalation (mmHg), reflecting alveolar CO₂."],
    hr: ["Heart rate", "Median instantaneous heart rate computed from consecutive ECG R–R intervals (beats per minute)."],
    tptef: ["tPTEF/Te", "Time from the start of expiration to peak expiratory flow, divided by total expiratory time."],
    tptif: ["tPTIF/Ti", "Time from the start of inspiration to peak inspiratory flow, divided by total inspiratory time."],
    vee: ["Vee", "End-expiratory volume above the relaxed resting level. A positive value indicates air remaining above that level."],
    pmus: ["P_mus", "Modelled pressure produced by the breathing muscles, in cmH₂O; a proxy for respiratory drive, not a direct measurement of nerve firing."],
    ar1: ["AR(1) φ", "Lag-one correlation of successive breath durations. Positive values indicate persistence in breathing timing."],
    rsa: ["RSA", "Respiratory sinus arrhythmia: the heart-rate swing over a breath, estimated from R–R intervals."],
    slope: ["Phase III slope", "Rate of CO₂ rise during the alveolar plateau of expiration (mmHg/s). A steeper slope can reflect uneven regional emptying."],
    exCi: ["Bayesian posterior CI", "Shades live 50% (inner) and 90% (outer) credible intervals for how closely hidden physiology can be inferred from the recorded sensors above (28-draw browser ensemble). The band stays tight when sensors track breathing directly and widens during belt clipping, breath holds, airway obstruction, or weak ageing RSA. Offline Python MCMC/SBI is more exact."],
    labCi: ["Bayesian prior predictive CI", "Shades live 50% (inner) and 90% (outer) prior predictive bands around each sensor using phrenic’s population and hardware priors (belt gain, BMI-driven MRI B₀ scaling, dead space, CVR, and age-dependent RSA/PPG). Calibrated airflow stays narrow while uncalibrated belts, MRI B₀, and wearables fan out across individuals."]
  };
  var pop = document.createElement("div"), anchor = null, pinned = false;
  pop.className = "info-popover"; pop.id = "metricInfo"; pop.setAttribute("role","tooltip"); pop.hidden = true;
  document.body.appendChild(pop);
  function closeInfo() {
    if (anchor) anchor.setAttribute("aria-expanded","false");
    anchor = null; pinned = false; pop.hidden = true;
  }
  function openInfo(b, lock) {
    if (anchor && anchor !== b) closeInfo();
    anchor = b; pinned = lock; pop.textContent = INFO[b.dataset.tip][1]; pop.hidden = false;
    b.setAttribute("aria-expanded","true");
    var r = b.getBoundingClientRect(), w = pop.offsetWidth, h = pop.offsetHeight;
    pop.style.left = Math.max(10, Math.min(innerWidth-w-10,r.left)) + "px";
    pop.style.top = Math.max(8, r.bottom+h+8 < innerHeight ? r.bottom+6 : r.top-h-6) + "px";
  }
  App.info = { enhance: function (el) {
    el.querySelectorAll("[data-info]").forEach(function (placeholder) {
      var key = placeholder.dataset.info, b = document.createElement("button");
      b.type = "button"; b.className = "info-trigger"; b.textContent = "?"; b.dataset.tip = key;
      b.setAttribute("aria-label", "About " + INFO[key][0]); b.setAttribute("aria-expanded","false"); b.setAttribute("aria-describedby","metricInfo");
      b.addEventListener("pointerenter",function(e){if(e.pointerType !== "touch" && !pinned) openInfo(b,false);});
      b.addEventListener("pointerleave",function(){if(anchor===b && !pinned && document.activeElement!==b) closeInfo();});
      b.addEventListener("focus", function(){if(!pinned || anchor!==b) openInfo(b,false);});
      b.addEventListener("blur",function(){if(anchor===b && !pinned) closeInfo();});
      b.addEventListener("click",function(){if(anchor===b && pinned) closeInfo(); else openInfo(b,true);});
      placeholder.replaceWith(b);
    });
  }};
  document.addEventListener("pointerdown",function(e){if(anchor && !anchor.contains(e.target) && !pop.contains(e.target)) closeInfo();});
  document.addEventListener("keydown",function(e){if(e.key==="Escape") closeInfo();});
  window.addEventListener("scroll",closeInfo,{passive:true});
  window.addEventListener("resize",closeInfo);

  function parse(h) {
    var out = {};
    new URLSearchParams((h || "").replace(/^#/, "")).forEach(function (v, k) { out[k] = v; });
    return out;
  }
  function build(mode) { return "#" + new URLSearchParams(Object.assign({ mode: mode }, spaces[mode].hash())).toString(); }
  // Record workspace changes in the address bar without adding history entries.
  App.updateHash = function () {
    if (!current) return;
    var h = build(current);
    if (h !== location.hash) history.replaceState(null, "", h);
  };

  function show(mode, params) {
    closeInfo();
    if (!spaces[mode]) mode = "explore";
    if (current && current !== mode) spaces[current].deactivate();
    current = mode;
    document.querySelectorAll(".ws").forEach(function (s) { s.hidden = s.dataset.ws !== mode; });
    document.querySelectorAll(".tabs [data-mode]").forEach(function (a) {
      var on = a.dataset.mode === mode;
      a.setAttribute("aria-selected", String(on));
      a.tabIndex = on ? 0 : -1;
    });
    document.body.dataset.mode = mode;
    var slot = document.querySelector('.ws[data-ws="' + mode + '"] [data-stage]');
    if (slot && App.stage) App.stage.attach(slot);
    spaces[mode].activate(params || {});
    App.fill(document.querySelector('.ws[data-ws="' + mode + '"]'));
    document.title = spaces[mode].title + " \u00b7 phrenic breathing simulator";
    App.updateHash();
  }
  function route() { var p = parse(location.hash), m = p.mode || "explore"; delete p.mode; show(m, p); }

  function loop(ts) {
    requestAnimationFrame(loop);
    if (current && spaces[current].frame) spaces[current].frame(ts);
  }

  App.boot = function () {
    document.querySelectorAll(".tabs [data-mode]").forEach(function (a) {
      a.addEventListener("click", function (e) {
        e.preventDefault();
        if (a.dataset.mode !== current) location.hash = build(a.dataset.mode);
      });
      a.addEventListener("keydown", function (e) {
        if (e.key !== "ArrowRight" && e.key !== "ArrowLeft") return;
        var tabs = Array.prototype.slice.call(document.querySelectorAll(".tabs [data-mode]")), i = tabs.indexOf(a);
        var next = tabs[(i + (e.key === "ArrowRight" ? 1 : tabs.length - 1)) % tabs.length];
        next.focus(); next.click();
      });
    });
    window.addEventListener("hashchange", route);
    document.addEventListener("input", function (e) { if (e.target.type === "range") App.fill(e.target.parentNode); });
    var timer = null;
    window.addEventListener("resize", function () {
      clearTimeout(timer);
      timer = setTimeout(function () { if (current) spaces[current].resize(); }, 120);
    });
    App.info.enhance(document);
    route();
    requestAnimationFrame(loop);
    if ("serviceWorker" in navigator && location.protocol === "https:") navigator.serviceWorker.register("sw.js");
  };

  App.register("reconstruct", {
    title: "Reconstruct",
    activate: function () { if (window.ReconstructView) window.ReconstructView.activate(); },
    deactivate: function () {},
    resize: function () { if (window.ReconstructView) window.ReconstructView.resize(); },
    hash: function () { return {}; }
  });
})();
