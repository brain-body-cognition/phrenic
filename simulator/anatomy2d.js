/*
 * Flat fallbacks for the anatomy stage, drawn on navy: an editorial cutaway ("diagram")
 * and the bell-jar and balloon teaching model ("jar"). Used when WebGL or the GLB is
 * unavailable, or when chosen in Lab.
 */
(function (root) {
  "use strict";
  var C = {
    stroke: "#e6edf5", muted: "#9fb0c3", line: "rgba(230,237,245,0.28)", fill: "rgba(230,237,245,0.10)",
    air: "#01cfba", drive: "#f5c542", belt: "#7fb0de", heart: "#e85d56", co2: "#b49ae6", alt: "#f08a5d", lung: "#e8a49e"
  };
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }
  function frameBox(svg) {
    var rect = svg.getBoundingClientRect();
    var w = Math.max(220, Math.floor(rect.width || 300)), h = Math.max(240, Math.floor(rect.height || 300));
    svg.setAttribute("viewBox", "0 0 " + w + " " + h);
    return { w: w, h: h };
  }
  function arrowPath(cx, ay, sc, dir, len, head) {
    return dir > 0
      ? "M " + cx + " " + (ay - len * sc) + " L " + cx + " " + (ay + len * sc) + " M " + (cx - 5 * sc) + " " + (ay + head * sc) + " L " + cx + " " + (ay + len * sc) + " L " + (cx + 5 * sc) + " " + (ay + head * sc)
      : "M " + cx + " " + (ay + len * sc) + " L " + cx + " " + (ay - len * sc) + " M " + (cx - 5 * sc) + " " + (ay - head * sc) + " L " + cx + " " + (ay - len * sc) + " L " + (cx + 5 * sc) + " " + (ay - head * sc);
  }

  function diagram(svg, f, layers) {
    var b = frameBox(svg), w = b.w, h = b.h, cx = w * 0.5, cy = h * 0.47, sc = Math.min(w, h) / 330;
    var vf = clamp(f.vFast, 0, 1.2), vs = clamp(f.vSlow, 0, 1.2), expR = 1 + 0.46 * vf, expL = 1 + 0.46 * vs;
    var rcPx = clamp(f.rc, -0.35, 0.9) * 44 * sc, abPx = clamp(f.ab, -0.25, 0.95) * 46 * sc;
    var glotGap = f.closed ? 2 * sc : 11 * sc, dir = Math.abs(f.flow) < 0.03 ? 0 : (f.flow > 0 ? 1 : -1);
    var paradox = f.closed && f.pmus > 0.4, out = "";

    out += '<rect x="' + (cx - 8 * sc) + '" y="' + (cy - 108 * sc) + '" width="' + (16 * sc) + '" height="' + (56 * sc) + '" rx="' + (3 * sc) + '" fill="' + C.fill + '" stroke="' + C.stroke + '" stroke-width="' + (1.4 * sc) + '"/>';
    for (var tr = 0; tr < 5; tr++) {
      var ty = cy - 90 * sc + tr * 8 * sc;
      out += '<line x1="' + (cx - 7 * sc) + '" y1="' + ty + '" x2="' + (cx + 7 * sc) + '" y2="' + ty + '" stroke="' + C.line + '" stroke-width="' + (1.8 * sc) + '"/>';
    }
    out += '<path d="M ' + (cx - 6 * sc) + ' ' + (cy - 54 * sc) + ' L ' + (cx - 34 * sc) + ' ' + (cy - 26 * sc) + ' M ' + (cx + 6 * sc) + ' ' + (cy - 54 * sc) + ' L ' + (cx + 34 * sc) + ' ' + (cy - 26 * sc) + '" fill="none" stroke="' + C.stroke + '" stroke-width="' + (4.5 * sc) + '" stroke-linecap="round" opacity="0.6"/>';
    var gCol = f.closed ? C.muted : C.air;
    out += '<rect x="' + (cx - 16 * sc) + '" y="' + (cy - 103 * sc) + '" width="' + (16 * sc - glotGap * 0.5) + '" height="' + (7 * sc) + '" rx="2" fill="' + gCol + '"/>';
    out += '<rect x="' + (cx + glotGap * 0.5) + '" y="' + (cy - 103 * sc) + '" width="' + (16 * sc - glotGap * 0.5) + '" height="' + (7 * sc) + '" rx="2" fill="' + gCol + '"/>';
    if (dir) out += '<path d="' + arrowPath(cx, cy - 126 * sc, sc, dir, 12, 5) + '" fill="none" stroke="' + C.air + '" stroke-width="' + (2.4 * sc) + '" stroke-linecap="round" stroke-linejoin="round"/>';

    var rLung = 'M ' + (14 * sc) + ' ' + (-56 * sc) + ' C ' + (-8 * sc) + ' ' + (-62 * sc) + ',' + (-44 * sc) + ' ' + (-24 * sc) + ',' + (-46 * sc) + ' ' + (32 * sc) +
      ' C ' + (-46 * sc) + ' ' + (56 * sc) + ',' + (-26 * sc) + ' ' + (62 * sc) + ',' + (12 * sc) + ' ' + (52 * sc) +
      ' C ' + (22 * sc) + ' ' + (48 * sc) + ',' + (22 * sc) + ' ' + (-36 * sc) + ',' + (14 * sc) + ' ' + (-56 * sc) + ' Z';
    var lLung = 'M ' + (-14 * sc) + ' ' + (-56 * sc) + ' C ' + (8 * sc) + ' ' + (-62 * sc) + ',' + (44 * sc) + ' ' + (-24 * sc) + ',' + (46 * sc) + ' ' + (32 * sc) +
      ' C ' + (46 * sc) + ' ' + (56 * sc) + ',' + (26 * sc) + ' ' + (62 * sc) + ',' + (-6 * sc) + ' ' + (52 * sc) +
      ' C ' + (-2 * sc) + ' ' + (32 * sc) + ',' + (-12 * sc) + ' ' + (20 * sc) + ',' + (-22 * sc) + ' ' + (8 * sc) +
      ' C ' + (-24 * sc) + ' ' + (-12 * sc) + ',' + (-20 * sc) + ' ' + (-38 * sc) + ',' + (-14 * sc) + ' ' + (-56 * sc) + ' Z';
    var leftCol = f.het > 0.05 ? C.co2 : C.lung;
    out += '<g transform="translate(' + (cx - 36 * sc) + ',' + (cy + 4 * sc) + ') scale(' + expR.toFixed(3) + ',' + (0.94 + 0.14 * expR).toFixed(3) + ')"><path d="' + rLung + '" fill="' + C.lung + '" fill-opacity="0.28" stroke="' + C.lung + '" stroke-width="' + (1.8 * sc) + '"/></g>';
    out += '<path d="M ' + (cx - 32 * sc) + ' ' + (cy - 26 * sc) + ' L ' + (cx - 54 * sc) + ' ' + (cy - 34 * sc) + ' M ' + (cx - 32 * sc) + ' ' + (cy - 26 * sc) + ' L ' + (cx - 58 * sc) + ' ' + (cy + 2 * sc) +
      ' M ' + (cx - 44 * sc) + ' ' + (cy - 12 * sc) + ' L ' + (cx - 48 * sc) + ' ' + (cy + 28 * sc) + '" fill="none" stroke="' + C.stroke + '" stroke-width="' + (1.5 * sc) + '" opacity="0.5" stroke-linecap="round"/>';
    out += '<g transform="translate(' + (cx + 36 * sc) + ',' + (cy + 4 * sc) + ') scale(' + expL.toFixed(3) + ',' + (0.94 + 0.14 * expL).toFixed(3) + ')"><path d="' + lLung + '" fill="' + leftCol + '" fill-opacity="0.3" stroke="' + leftCol + '" stroke-width="' + (1.8 * sc) + '"/></g>';

    if (layers.heart) {
      var fl = f.beatFlash || 0, hs = 1 + 0.16 * fl, tilt = clamp((f.vol - f.vMid) * 16, -22, 22);
      var ring = fl > 0.15 ? '<circle cx="4" cy="4" r="' + ((22 + 14 * (1 - fl)) * sc) + '" fill="none" stroke="' + C.heart + '" stroke-width="' + (1.4 * sc) + '" opacity="' + (0.65 * fl).toFixed(2) + '"/>' : "";
      out += '<g transform="translate(' + (cx + 12 * sc) + ',' + (cy + 14 * sc) + ') rotate(' + tilt.toFixed(1) + ') scale(' + hs.toFixed(3) + ')">' + ring +
        '<path d="M 0 ' + (-21 * sc) + ' C ' + (-20 * sc) + ' ' + (-26 * sc) + ',' + (-24 * sc) + ' ' + (5 * sc) + ',' + (5 * sc) + ' ' + (28 * sc) + ' C ' + (28 * sc) + ' ' + (10 * sc) + ',' + (21 * sc) + ' ' + (-22 * sc) + ',0 ' + (-21 * sc) + ' Z" fill="' + C.heart + '" opacity="' + (0.78 + 0.22 * fl).toFixed(2) + '"/></g>';
    }
    var diaY = cy + 74 * sc + abPx, diaArch = cy + 44 * sc + abPx * 1.12;
    out += '<path d="M ' + (cx - 94 * sc) + ' ' + diaY + ' Q ' + cx + ' ' + diaArch + ' ' + (cx + 94 * sc) + ' ' + diaY + '" fill="none" stroke="' + C.drive + '" stroke-width="' + (4.8 * sc) + '" stroke-linecap="round"/>';
    if (layers.ribs) {
      for (var k = 0; k < 6; k++) {
        var ry = cy - 64 * sc + k * 23 * sc - rcPx * 0.24, rw = (72 + 16 * Math.sin(k / 5 * Math.PI)) * sc + rcPx * 0.65;
        out += '<path d="M ' + (cx - rw) + ' ' + ry + ' Q ' + (cx - rw - 8 * sc) + ' ' + (ry + 11 * sc) + ' ' + (cx - rw * 0.34) + ' ' + (ry + 14 * sc) + '" fill="none" stroke="' + C.line + '" stroke-width="' + (3.4 * sc) + '" stroke-linecap="round"/>';
        out += '<path d="M ' + (cx + rw) + ' ' + ry + ' Q ' + (cx + rw + 8 * sc) + ' ' + (ry + 11 * sc) + ' ' + (cx + rw * 0.34) + ' ' + (ry + 14 * sc) + '" fill="none" stroke="' + C.line + '" stroke-width="' + (3.4 * sc) + '" stroke-linecap="round"/>';
      }
      if (paradox) out += '<path d="M ' + (cx - 104 * sc) + ' ' + (cy - 6 * sc) + ' L ' + (cx - 84 * sc) + ' ' + (cy - 6 * sc) + ' M ' + (cx + 104 * sc) + ' ' + (cy - 6 * sc) + ' L ' + (cx + 84 * sc) + ' ' + (cy - 6 * sc) + '" fill="none" stroke="' + C.drive + '" stroke-width="' + (2 * sc) + '" stroke-linecap="round"/>';
    }
    if (layers.belt) {
      var bw = 88 * sc + abPx * 0.72, bCol = f.clipped ? C.alt : C.belt;
      out += '<rect x="' + (cx - bw) + '" y="' + (cy + 98 * sc) + '" width="' + (2 * bw) + '" height="' + (11 * sc) + '" rx="2" fill="' + bCol + '" opacity="' + (f.clipped ? 0.95 : 0.7) + '"/>';
      if (f.clipped) out += '<text x="' + cx + '" y="' + (cy + 124 * sc) + '" text-anchor="middle" fill="' + C.alt + '" font-size="11" font-family="IBM Plex Sans, sans-serif">Belt clipped at rail</text>';
    }
    svg.innerHTML = out;
  }

  function jar(svg, f) {
    var b = frameBox(svg), w = b.w, h = b.h, cx = w * 0.46, cy = h * 0.48, sc = Math.min(w, h) / 330;
    var vf = clamp(f.vFast, 0, 1.2), vs = clamp(f.vSlow, 0, 1.2), r1 = (24 + 26 * vf) * sc, r2 = (24 + 26 * vs) * sc;
    var pull = clamp(f.ab, -0.25, 0.95) * 44 * sc, jarL = cx - 84 * sc, jarR = cx + 84 * sc, jarBot = cy + 72 * sc, jarTop = cy - 72 * sc;
    var sheetMid = jarBot - 16 * sc + pull * 1.15, col2 = f.het > 0.05 ? C.co2 : C.lung, dir = Math.abs(f.flow) < 0.03 ? 0 : (f.flow > 0 ? 1 : -1);
    var gx = cx + 108 * sc, gy = cy - 45 * sc, gh = 96 * sc, palv = clamp(f.alv || 0, -6, 6), gMid = gy + gh * 0.5, gBar = (palv / 6) * (gh * 0.46);
    var tubes = 'M ' + cx + ' ' + (jarTop - 48 * sc) + ' L ' + cx + ' ' + (cy - 34 * sc) + ' L ' + (cx - 38 * sc) + ' ' + (cy - 14 * sc) + ' M ' + cx + ' ' + (cy - 34 * sc) + ' L ' + (cx + 38 * sc) + ' ' + (cy - 14 * sc);
    svg.innerHTML =
      '<path d="M ' + (cx - 22 * sc) + ' ' + (jarTop - 32 * sc) + ' L ' + (cx - 22 * sc) + ' ' + (jarTop - 6 * sc) +
        ' C ' + (cx - 64 * sc) + ' ' + (jarTop - 2 * sc) + ',' + jarL + ' ' + (jarTop + 18 * sc) + ',' + jarL + ' ' + (jarTop + 44 * sc) + ' L ' + jarL + ' ' + jarBot +
        ' M ' + (cx + 22 * sc) + ' ' + (jarTop - 32 * sc) + ' L ' + (cx + 22 * sc) + ' ' + (jarTop - 6 * sc) +
        ' C ' + (cx + 64 * sc) + ' ' + (jarTop - 2 * sc) + ',' + jarR + ' ' + (jarTop + 18 * sc) + ',' + jarR + ' ' + (jarTop + 44 * sc) + ' L ' + jarR + ' ' + jarBot + '" fill="none" stroke="' + C.stroke + '" stroke-width="' + (2.2 * sc) + '"/>' +
      '<rect x="' + (cx - 20 * sc) + '" y="' + (jarTop - 36 * sc) + '" width="' + (40 * sc) + '" height="' + (16 * sc) + '" fill="' + C.fill + '" stroke="' + C.stroke + '" stroke-width="' + (1.2 * sc) + '"/>' +
      '<path d="' + tubes + '" fill="none" stroke="' + C.stroke + '" stroke-width="' + (5.5 * sc) + '" stroke-linecap="round"/>' +
      '<path d="' + tubes + '" fill="none" stroke="#0b1e33" stroke-width="' + (2.8 * sc) + '" stroke-linecap="round"/>' +
      (f.closed ? '<rect x="' + (cx - 11 * sc) + '" y="' + (jarTop - 48 * sc) + '" width="' + (22 * sc) + '" height="' + (7 * sc) + '" fill="' + C.muted + '"/>' : "") +
      (dir ? '<path d="' + arrowPath(cx, cy - 132 * sc, sc, dir, 10, 4) + '" fill="none" stroke="' + C.air + '" stroke-width="' + (2.4 * sc) + '" stroke-linecap="round" stroke-linejoin="round"/>' : "") +
      '<ellipse cx="' + (cx - 38 * sc) + '" cy="' + (cy + 14 * sc) + '" rx="' + r1 + '" ry="' + (r1 * 1.28) + '" fill="' + C.lung + '" fill-opacity="0.34" stroke="' + C.lung + '" stroke-width="' + (2 * sc) + '"/>' +
      '<ellipse cx="' + (cx + 38 * sc) + '" cy="' + (cy + 14 * sc) + '" rx="' + r2 + '" ry="' + (r2 * 1.28) + '" fill="' + col2 + '" fill-opacity="0.34" stroke="' + col2 + '" stroke-width="' + (2 * sc) + '"/>' +
      '<path d="M ' + jarL + ' ' + jarBot + ' Q ' + cx + ' ' + sheetMid + ' ' + jarR + ' ' + jarBot + '" fill="none" stroke="' + C.drive + '" stroke-width="' + (5 * sc) + '" stroke-linecap="round"/>' +
      '<line x1="' + cx + '" y1="' + ((jarBot + sheetMid) * 0.5) + '" x2="' + cx + '" y2="' + ((jarBot + sheetMid) * 0.5 + 22 * sc) + '" stroke="' + C.stroke + '" stroke-width="' + (2 * sc) + '"/>' +
      '<circle cx="' + cx + '" cy="' + ((jarBot + sheetMid) * 0.5 + 26 * sc) + '" r="' + (6 * sc) + '" fill="' + C.drive + '"/>' +
      '<line x1="' + gx + '" y1="' + gy + '" x2="' + gx + '" y2="' + (gy + gh) + '" stroke="' + C.line + '" stroke-width="' + (5 * sc) + '" stroke-linecap="round"/>' +
      '<line x1="' + (gx - 6 * sc) + '" y1="' + gMid + '" x2="' + (gx + 6 * sc) + '" y2="' + gMid + '" stroke="' + C.muted + '" stroke-width="1"/>' +
      '<line x1="' + gx + '" y1="' + gMid + '" x2="' + gx + '" y2="' + (gMid - gBar) + '" stroke="' + C.air + '" stroke-width="' + (5 * sc) + '" stroke-linecap="round"/>' +
      '<text x="' + gx + '" y="' + (gy - 8 * sc) + '" text-anchor="middle" fill="' + C.muted + '" font-size="10.5" font-family="IBM Plex Sans, sans-serif">P_alv</text>' +
      '<text x="' + gx + '" y="' + (gy + gh + 14 * sc) + '" text-anchor="middle" fill="' + C.air + '" font-size="10.5" font-family="IBM Plex Sans, sans-serif">' + (palv >= 0 ? "+" : "") + palv.toFixed(1) + '</text>';
  }

  root.PhrenicAnatomy2D = { diagram: diagram, jar: jar, colours: C };
})(window);
