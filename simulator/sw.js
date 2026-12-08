/* Offline support: network first, falling back to the last cached copy. */
var CACHE = "phrenic-v16";
var SHELL = ["./", "index.html", "styles.css", "theme.js", "plot.js", "sim.js", "ci.js", "stream.js", "catalog.js", "anatomy2d.js", "subject2d-body.js", "subject2d.js", "anatomy.js",
  "companions/", "companions/index.html", "companions/companions.css", "companions/runner.js", "companions/vitaldb-sedation.js", "companions/fmri-pseudomotion.js",
  "domains-extra.js", "reconstruct_data.js", "reconstruct.js", "lab-plots.js", "spectral.js", "monitors.js", "explore.js", "compare.js", "lab.js", "architecture.js", "shell.js", "boot.js",
  "vendor/three.min.js", "vendor/GLTFLoader.js", "vendor/DRACOLoader.js",
  "assets/draco/draco_decoder.wasm", "assets/draco/draco_wasm_wrapper.js", "assets/thorax_v2.glb", "assets/bbc-logo.png",
  "fonts/newsreader-500.ttf", "fonts/newsreader-600.ttf", "fonts/ibm-plex-sans-400.ttf", "fonts/ibm-plex-sans-500.ttf", "fonts/ibm-plex-sans-600.ttf",
  "manifest.webmanifest", "assets/icon-192.png", "assets/icon-512.png",
  "assets/icon-maskable-192.png", "assets/icon-maskable-512.png"];
self.addEventListener("install", function (e) { e.waitUntil(caches.open(CACHE).then(function (c) { return c.addAll(SHELL); })); self.skipWaiting(); });
self.addEventListener("activate", function (e) {
  e.waitUntil(caches.keys().then(function (keys) { return Promise.all(keys.filter(function (k) { return k !== CACHE; }).map(function (k) { return caches.delete(k); })); }));
  self.clients.claim();
});
self.addEventListener("fetch", function (e) {
  if (e.request.method !== "GET" || new URL(e.request.url).origin !== location.origin) return;
  e.respondWith(fetch(e.request).then(function (res) {
    var copy = res.clone();
    if (res.ok) caches.open(CACHE).then(function (c) { c.put(e.request, copy); });
    return res;
  }).catch(function () { return caches.match(e.request, { ignoreSearch: true }); }));
});
