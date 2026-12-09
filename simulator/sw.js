/* A versioned, install-time snapshot keeps the simulator usable offline and avoids mixing releases. */
var CACHE = "phrenic-web-v17-" + self.registration.scope;
var SHELL = ["./", "index.html", "styles.css", "theme.js", "plot.js", "sim.js", "ci.js", "stream.js", "catalog.js", "anatomy2d.js", "subject2d-body.js", "subject2d.js", "anatomy.js",
  "companions/", "companions/index.html", "companions/companions.css", "companions/runner.js", "companions/vitaldb-sedation.js", "companions/fmri-pseudomotion.js",
  "domains-extra.js", "reconstruct_data.js", "reconstruct.js", "lab-plots.js", "spectral.js", "monitors.js", "explore.js", "compare.js", "lab.js", "architecture.js", "shell.js", "boot.js",
  "vendor/three.min.js", "vendor/GLTFLoader.js", "vendor/DRACOLoader.js",
  "assets/draco/draco_decoder.js", "assets/draco/draco_decoder.wasm", "assets/draco/draco_wasm_wrapper.js", "assets/thorax_v2.glb", "assets/bbc-logo.png",
  "assets/phrenic-icon-light.svg",
  "fonts/newsreader-500.ttf", "fonts/newsreader-600.ttf", "fonts/ibm-plex-sans-400.ttf", "fonts/ibm-plex-sans-500.ttf", "fonts/ibm-plex-sans-600.ttf",
  "pwa.js", "assets/ATTRIBUTION.md", "manifest.webmanifest", "assets/icon-192.png", "assets/icon-512.png",
  "assets/icon-maskable-192.png", "assets/icon-maskable-512.png"];
var scope = self.registration.scope;
var urls = new Set(SHELL.map(function (path) { return new URL(path, scope).href; }));
self.addEventListener("install", function (e) {
  // An incomplete download must not replace a working offline release.
  e.waitUntil(caches.open(CACHE).then(function (c) {
    return c.addAll(SHELL.map(function (path) { return new Request(new URL(path, scope), { cache: "reload" }); }));
  }));
});
self.addEventListener("activate", function (e) {
  e.waitUntil(caches.keys().then(function (keys) {
    return Promise.all(keys.filter(function (k) {
      return k !== CACHE && (/^phrenic-v\d+$/.test(k) || (k.startsWith("phrenic-web-") && k.endsWith(scope)));
    }).map(function (k) { return caches.delete(k); }));
  }).then(function () { return self.clients.claim(); }));
});
self.addEventListener("fetch", function (e) {
  if (e.request.method !== "GET") return;
  var url = new URL(e.request.url);
  if (!url.href.startsWith(scope)) return;
  url.search = "";
  url.hash = "";
  // All simulator files, including the 3D model, are cached under canonical URLs.
  // Query strings on static assets are release cache-busters, not distinct content.
  if (urls.has(url.href)) {
    e.respondWith(caches.open(CACHE).then(function (c) {
      return c.match(url.href).then(function (res) { return res || fetch(e.request); });
    }));
  } else if (e.request.mode === "navigate") {
    // Documentation and external resources are not advertised as offline-ready.
    e.respondWith(fetch(e.request).catch(function () {
      var back = new URL("./", scope).href;
      return new Response('<!doctype html><meta name="viewport" content="width=device-width,initial-scale=1"><title>Offline</title><h1>This page needs an internet connection</h1><p><a href="' + back + '">Return to the offline phrenic web simulator</a></p>', { headers: { "Content-Type": "text/html; charset=utf-8" } });
    }));
  }
});
