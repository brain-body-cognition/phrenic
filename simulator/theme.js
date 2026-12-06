/* Semantic colours shared by the 3D stage, pins, traces and loops.
   Each channel has a shade for white panels and a brighter one for the navy stage. */
(function (root) {
  "use strict";
  var T = {
    ink: "#0b1e33", navy: "#0b1e33", muted: "#586577", faint: "#9aa5b1", line: "#d8dde4", grid: "#eef1f5",
    paper: "#ffffff", brand: "#01cfba",
    sans: '"IBM Plex Sans", Helvetica, Arial, sans-serif',
    serif: '"Newsreader", Georgia, serif',
    air: ["#007a70", "#01cfba"],    // airflow, lung volume, first comparison preset
    drive: ["#c98a18", "#f5c542"],  // phrenic drive, P_mus
    belt: ["#2b5d8a", "#7fb0de"],   // chest and abdomen bands, AC belt
    heart: ["#b8322c", "#e85d56"],  // heart, ECG, PPG, vagal coupling
    co2: ["#6d4c9f", "#b49ae6"],    // capnography, BOLD
    alt: ["#c8501c", "#f08a5d"]     // second comparison preset, clipping, loose strap, artefacts
  };
  T.on = function (tone, dark) { return T[tone] ? T[tone][dark ? 1 : 0] : (dark ? "#e6edf5" : T.ink); };
  T.rgba = function (hex, a) {
    var n = parseInt(hex.slice(1), 16);
    return "rgba(" + (n >> 16 & 255) + "," + (n >> 8 & 255) + "," + (n & 255) + "," + a + ")";
  };
  T.hex = function (hex) { return parseInt(hex.slice(1), 16); };
  root.PhrenicTheme = T;
})(window);
