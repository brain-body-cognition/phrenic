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
