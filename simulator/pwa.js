/* Install affordance and honest offline readiness; no dependencies or external requests. */
(function () {
  "use strict";
  var App = window.Phrenic, promptEvent = null, registration = null;
  var btn = document.getElementById("pwaInstall"), help = document.getElementById("pwaHelp"),
    instructions = document.getElementById("pwaInstructions"), status = document.getElementById("pwaStatus"),
    footer = document.getElementById("pwaOfflineStatus");
  function installed() { return matchMedia("(display-mode: standalone)").matches || navigator.standalone === true; }
  function setStatus(message) { status.textContent = message; footer.textContent = message; }
  function refresh() {
    btn.hidden = installed() || !window.isSecureContext;
    if (registration && registration.active && navigator.serviceWorker.controller) {
      setStatus(registration.waiting ? "Update ready. Close all phrenic web windows and reopen to use it." : "Offline simulator ready" + (navigator.onLine ? "." : " · Offline"));
    }
  }
  function showHelp() {
    instructions.textContent = installed() ? "The installed simulator and paper companions run without a connection once the offline download finishes. Documentation and external links need internet." :
      "On Android, use Chrome’s Install app or Add to Home screen menu. On iPhone or iPad, open in Safari, tap Share, then Add to Home Screen. On desktop, use the browser’s install option. Wait for the offline download before disconnecting.";
    help.hidden = false;
    document.getElementById("pwaClose").focus();
    refresh();
  }
  // Capture the native prompt early, before boot.
  window.addEventListener("beforeinstallprompt", function (e) { e.preventDefault(); promptEvent = e; refresh(); });
  window.addEventListener("appinstalled", function () { promptEvent = null; refresh(); });
  App.pwa = { init: function () {
    btn.addEventListener("click", async function () {
      if (!promptEvent) { showHelp(); return; }
      var event = promptEvent; promptEvent = null;
      try { await event.prompt(); await event.userChoice; } catch (_) { showHelp(); }
      refresh();
    });
    document.getElementById("pwaHelpLink").addEventListener("click", function (e) { e.preventDefault(); window.scrollTo(0, 0); showHelp(); });
    document.getElementById("pwaClose").addEventListener("click", function () { help.hidden = true; if (!btn.hidden) btn.focus(); });
    document.querySelector(".mobile-signals").addEventListener("click", function (e) { e.preventDefault(); document.getElementById("exSignals").scrollIntoView({ block: "start", behavior: "auto" }); });
    window.addEventListener("online", refresh); window.addEventListener("offline", refresh);
    matchMedia("(display-mode: standalone)").addEventListener("change", refresh);
    if (!("serviceWorker" in navigator) || !window.isSecureContext) { setStatus("Offline installation requires a supported browser and secure connection."); return; }
    btn.hidden = installed();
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
