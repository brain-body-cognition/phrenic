/* Create the shared stage once every workspace has registered, then start. */
(function () {
  "use strict";
  window.Phrenic.stage = new window.PhrenicAnatomy();
  window.Phrenic.boot();
})();
