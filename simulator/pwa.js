/* Offline readiness and mobile navigation; installation uses the browser menu. */
(function () {
  "use strict";
  var App = window.Phrenic, registration = null;
  var footer = document.getElementById("pwaOfflineStatus");
  function setStatus(message) { footer.textContent = message; }
  function refresh() {
    if (registration && registration.active && navigator.serviceWorker.controller) {
      setStatus(registration.waiting ? "Update ready. Close all phrenic Lab windows and reopen to use it." : "Offline simulator ready" + (navigator.onLine ? "." : " · Offline"));
    }
  }
  App.pwa = { init: function () {
    document.querySelector(".mobile-signals").addEventListener("click", function (e) { e.preventDefault(); document.getElementById("exSignals").scrollIntoView({ block: "start", behavior: "auto" }); });
    window.addEventListener("online", refresh); window.addEventListener("offline", refresh);
    if (!("serviceWorker" in navigator) || !window.isSecureContext) { setStatus("Offline installation requires a supported browser and secure connection."); return; }
    setStatus("Preparing offline resources…");
    navigator.serviceWorker.getRegistration().then(function (existing) {
      if (existing && !navigator.onLine) return existing;
      return navigator.serviceWorker.register("sw.js").catch(function (err) { if (existing) return existing; throw err; });
    }).then(function (reg) {
      registration = reg;
      function watch(worker) {
        if (!worker) return;
        worker.addEventListener("statechange", function () {
          if (worker.state === "redundant" && !reg.active) setStatus("Offline download failed. Reload while online to retry.");
          refresh();
        });
      }
      watch(reg.installing); reg.addEventListener("updatefound", function () { watch(reg.installing); });
      navigator.serviceWorker.addEventListener("controllerchange", refresh);
      return navigator.serviceWorker.ready;
    }).then(refresh).catch(function () { setStatus("Offline download unavailable. Reload while online to retry."); });
  }};
})();
