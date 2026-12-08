/*
 * Shared Phrenic Paper Companion runner.
 * Registers declarative paper specs under window.PhrenicCompanions.register(spec),
 * renders either the programme index (no ?id=) or a live interactive companion (?id=<slug>),
 * handles URL state deep-linking, APA/BibTeX citation copy, and the live animation loop.
 */
(function (root) {
  "use strict";
  var T = root.PhrenicTheme, PL = root.PhrenicPlot;
  var REGISTRY = {}, ORDER = [];

  function $(id) { return document.getElementById(id); }
  function esc(s) {
    return String(s == null ? "" : s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }

  function formatCitation(p, html) {
    var parts = [];
    if (p.style === "ama") {
      parts.push((html ? esc(p.authors) : p.authors) + ". " + (html ? esc(p.title) : p.title) + ".");
      if (p.journal) parts.push((html ? "<em>" + esc(p.journal) + "</em>. " : p.journal + ". ") + p.year + ".");
      else if (p.venue) parts.push((html ? esc(p.venue) : p.venue) + ". " + p.year + ".");
      if (p.doi) parts.push("doi:" + (html ? esc(p.doi) : p.doi));
    } else {
      parts.push((html ? esc(p.authors) : p.authors) + " (" + p.year + "). " + (html ? esc(p.title) : p.title) + ".");
      if (p.journal) parts.push(html ? "<em>" + esc(p.journal) + "</em>." : p.journal + ".");
      else if (p.venue) parts.push((html ? esc(p.venue) : p.venue) + ".");
      if (p.doi) parts.push("https://doi.org/" + (html ? esc(p.doi) : p.doi));
    }
    return parts.join(" ");
  }

  function formatBibtex(spec) {
    var p = spec.paper, key = p.bibKey || (spec.id.replace(/[^a-z0-9]/gi, "") + p.year);
    var kind = p.status === "published" ? "article" : "misc";
    var lines = ["@" + kind + "{" + key + ","];
    lines.push("  author  = {" + (p.authorsBib || p.authors) + "},");
    lines.push("  title   = {{" + p.title + "}},");
    lines.push("  year    = {" + p.year + "},");
    if (p.journal) lines.push("  journal = {" + p.journal + "},");
    else if (p.venue) lines.push("  note    = {" + p.venue + "},");
    if (p.doi) lines.push("  doi     = {" + p.doi + "},");
    lines.push("  url     = {" + location.origin + location.pathname + "?id=" + spec.id + "}");
    lines.push("}");
    return lines.join("\n");
  }

  function statusBadge(p) {
    var cls = p.status === "published" ? "published" : p.status === "preprint" ? "preprint" : "";
    var txt = p.statusLabel || (p.status === "published" ? "Published" : p.status === "preprint" ? "Preprint" : "Manuscript in preparation");
    return '<span class="comp-status ' + cls + '">' + esc(txt) + "</span>";
  }

  function copyText(txt, statusEl, label) {
    function done(ok) {
      if (!statusEl) return;
      statusEl.textContent = ok ? label : "Copy failed";
      setTimeout(function () { statusEl.textContent = ""; }, 1800);
    }
    if (navigator.clipboard && window.isSecureContext) {
      navigator.clipboard.writeText(txt).then(function () { done(true); }, function () { done(false); });
    } else {
      try {
        var ta = document.createElement("textarea");
        ta.value = txt; ta.style.position = "fixed"; ta.style.opacity = "0";
        document.body.appendChild(ta); ta.select(); document.execCommand("copy"); ta.remove();
        done(true);
      } catch (e) { done(false); }
    }
  }

  // Reusable clean scientific line chart helper for companion bottom panels.
  function drawSeriesChart(cv, o) {
    if (!cv || !cv.parentElement) return;
    var w = Math.max(240, Math.round(cv.parentElement.clientWidth || 560)), h = o.h || 210;
    var ctx = PL.setup(cv, w, h);
    var padL = o.padL || 48, padR = o.rightAxis ? 46 : 14, padT = 26, padB = 30;
    var box = { l: padL, r: w - padR, t: padT, b: h - padB };
    var t0 = o.t0 || 0, t1 = o.t1 || 60;
    function X(t) { return box.l + (t - t0) / Math.max(1e-6, t1 - t0) * (box.r - box.l); }
    function rangeOf(list) {
      var lo = Infinity, hi = -Infinity;
      list.forEach(function (s) {
        for (var i = 0; i < s.y.length; i++) {
          var tx = s.t ? s.t[i] : i;
          if (tx < t0 || tx > t1) continue;
          var v = s.y[i]; if (!isFinite(v)) continue;
          if (v < lo) lo = v; if (v > hi) hi = v;
        }
      });
      if (!isFinite(lo)) return [0, 1];
      if (o.includeZero) { lo = Math.min(lo, 0); hi = Math.max(hi, 0); }
      if (hi - lo < 1e-4) { lo -= 0.5; hi += 0.5; }
      var m = (hi - lo) * 0.12; return [lo - m, hi + m];
    }
    var leftS = o.series.filter(function (s) { return !s.right; });
    var rightS = o.series.filter(function (s) { return s.right; });
    var lr = o.yLim || rangeOf(leftS), rr = rightS.length ? (o.yLimR || rangeOf(rightS)) : null;
    function YL(v) { return box.b - (v - lr[0]) / Math.max(1e-6, lr[1] - lr[0]) * (box.b - box.t); }
    function YR(v) { return box.b - (v - rr[0]) / Math.max(1e-6, rr[1] - rr[0]) * (box.b - box.t); }

    ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, w, h);

    // Legend across top-right
    if (o.legend && o.legend.length) {
      ctx.font = "11px " + T.sans;
      var rx = box.r;
      for (var li = o.legend.length - 1; li >= 0; li--) {
        var lg = o.legend[li], tw = ctx.measureText(lg.label).width;
        rx -= tw; ctx.fillStyle = T.muted; ctx.textAlign = "left"; ctx.fillText(lg.label, rx, 14); rx -= 18;
        if (lg.swatch) { ctx.fillStyle = lg.color; ctx.globalAlpha = 0.24; ctx.fillRect(rx, 6, 14, 8); ctx.globalAlpha = 1; }
        else if (lg.dots) { ctx.fillStyle = lg.color; ctx.beginPath(); ctx.arc(rx + 7, 10, 3, 0, 6.283); ctx.fill(); }
        else { ctx.strokeStyle = lg.color; ctx.lineWidth = 1.8; ctx.setLineDash(lg.dash || []); ctx.beginPath(); ctx.moveTo(rx, 10); ctx.lineTo(rx + 14, 10); ctx.stroke(); ctx.setLineDash([]); }
        rx -= 12;
      }
    }

    var off = o.labelOffset || 0, stepX = PL.timeStep(t1 - t0);
    var yt = PL.niceTicks(lr[0], lr[1], 4), ys = yt.length > 1 ? yt[1] - yt[0] : 1;
    ctx.font = "10.5px " + T.sans;
    for (var s = Math.ceil((t0 + off) / stepX - 1e-9) * stepX; s <= t1 + off + 1e-9; s += stepX) {
      var px = Math.round(X(s - off)) + 0.5;
      if (px < box.l - 1 || px > box.r + 1) continue;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(px, box.t); ctx.lineTo(px, box.b); ctx.stroke();
      if (px > box.l + 10 && px < box.r - 10) { ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(String(+s.toFixed(1)), px, box.b + 14); }
    }
    yt.forEach(function (v) {
      var py = Math.round(YL(v)) + 0.5;
      ctx.strokeStyle = "#eef1f5"; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke();
      ctx.fillStyle = T.muted; ctx.textAlign = "right"; ctx.fillText(PL.tickText(v, ys), box.l - 6, py + 3.5);
    });
    if (rr) {
      var ytr = PL.niceTicks(rr[0], rr[1], 4), ysr = ytr.length > 1 ? ytr[1] - ytr[0] : 1;
      ytr.forEach(function (v) { var py = Math.round(YR(v)) + 0.5; ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "left"; ctx.fillText(PL.tickText(v, ysr), box.r + 6, py + 3.5); });
    }
    ctx.strokeStyle = "#cbd5e1"; ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(box.l + 0.5, box.t); ctx.lineTo(box.l + 0.5, box.b + 0.5); ctx.lineTo(box.r, box.b + 0.5); ctx.stroke();
    if (rr) { ctx.beginPath(); ctx.moveTo(box.r + 0.5, box.t); ctx.lineTo(box.r + 0.5, box.b + 0.5); ctx.stroke(); }
    if (o.xLabel) { ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(o.xLabel, (box.l + box.r) / 2, h - 5); }
    if (o.yLabel) { ctx.save(); ctx.translate(12, (box.t + box.b) / 2); ctx.rotate(-Math.PI / 2); ctx.fillStyle = T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
    if (o.yLabelR && rr) { ctx.save(); ctx.translate(w - 10, (box.t + box.b) / 2); ctx.rotate(Math.PI / 2); ctx.fillStyle = o.rightColor || T.muted; ctx.textAlign = "center"; ctx.fillText(o.yLabelR, 0, 0); ctx.restore(); }

    ctx.save(); ctx.beginPath(); ctx.rect(box.l, box.t, box.r - box.l, box.b - box.t); ctx.clip();
    if (o.spans) {
      var lastLx = -Infinity;
      o.spans.forEach(function (sp) {
        if (sp[1] < t0 || sp[0] > t1) return;
        var sx0 = X(Math.max(t0, sp[0])), sx1 = X(Math.min(t1, sp[1]));
        ctx.fillStyle = sp[2] || T.alt[0]; ctx.globalAlpha = sp[4] !== undefined ? sp[4] : 0.14;
        ctx.fillRect(sx0, box.t, Math.max(2, sx1 - sx0), box.b - box.t); ctx.globalAlpha = 1;
        if (sp[3] && sx1 - sx0 > 14 && sx0 + 3 >= lastLx + 28) {
          ctx.font = "600 10px " + T.sans; ctx.fillStyle = sp[2] || T.muted; ctx.textAlign = "left";
          ctx.fillText(sp[3], sx0 + 4, box.t + 12);
          lastLx = sx0 + 4 + ctx.measureText(sp[3]).width;
        }
      });
    }
    if (o.hlines) {
      o.hlines.forEach(function (hl) {
        var py = Math.round(YL(hl.y)) + 0.5;
        ctx.strokeStyle = hl.color || "#334155"; ctx.lineWidth = hl.width || 1.2; ctx.setLineDash(hl.dash || [5, 4]);
        ctx.beginPath(); ctx.moveTo(box.l, py); ctx.lineTo(box.r, py); ctx.stroke(); ctx.setLineDash([]);
        if (hl.label) { ctx.font = "600 10px " + T.sans; ctx.fillStyle = hl.color || "#334155"; ctx.textAlign = "right"; ctx.fillText(hl.label, box.r - 6, py - 4); }
      });
    }
    o.series.forEach(function (s) {
      var Yf = s.right ? YR : YL;
      if (s.dots) {
        ctx.fillStyle = s.color;
        for (var i = 0; i < s.y.length; i++) {
          var tx = s.t ? s.t[i] : i;
          if (tx < t0 || tx > t1 || !isFinite(s.y[i])) continue;
          ctx.beginPath(); ctx.arc(X(tx), Yf(s.y[i]), s.r || 3.4, 0, 6.283); ctx.fill();
        }
        return;
      }
      ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.8; ctx.globalAlpha = s.alpha !== undefined ? s.alpha : 1;
      ctx.setLineDash(s.dash || []); ctx.beginPath();
      var started = false;
      for (var k = 0; k < s.y.length; k++) {
        var tk = s.t ? s.t[k] : k;
        if (tk < t0 - 1 || tk > t1 + 1) continue;
        if (!isFinite(s.y[k])) { started = false; continue; }
        var px2 = X(tk), py2 = Yf(s.y[k]);
        if (!started) { ctx.moveTo(px2, py2); started = true; } else ctx.lineTo(px2, py2);
      }
      ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
    });
    ctx.restore();
  }

  function renderIndex() {
    $("compTopLabel").textContent = "Paper companions";
    $("compOpenLab").hidden = true;
    $("compPaperLink").hidden = true;
    document.title = "Paper companions · phrenic";
    var cards = ORDER.map(function (id) {
      var sp = REGISTRY[id], p = sp.paper;
      return '<article class="comp-idx-card">' +
        '<div class="comp-eyebrow-row"><span class="comp-eyebrow">' + esc(sp.eyebrow) + '</span>' + statusBadge(p) + '</div>' +
        '<h2>' + esc(sp.headline) + '</h2>' +
        '<p>' + esc(sp.hook) + '</p>' +
        '<div class="comp-idx-cit">' + formatCitation(p, true) + '</div>' +
        '<div class="comp-idx-foot">' +
          '<span class="comp-eyebrow">' + sp.states.length + ' guided states</span>' +
          '<a class="comp-launch" href="?id=' + encodeURIComponent(id) + '">Open companion &rarr;</a>' +
        '</div>' +
      '</article>';
    }).join("");
    $("compRoot").innerHTML =
      '<div class="comp-idx-head">' +
        '<h1>Interactive paper companions</h1>' +
        '<p>Focused mechanistic explainers built on the shared <code>phrenic</code> engine. Each companion isolates one paper&rsquo;s exact levers, hardware artefacts, and empirical cohort benchmarks without cluttering the main workbench.</p>' +
      '</div>' +
      '<div class="comp-idx-grid">' + cards + '</div>';
  }

  function runCompanion(spec) {
    var p = spec.paper;
    $("compTopLabel").textContent = "Paper companion";
    $("compOpenLab").hidden = false;
    $("compPaperLink").hidden = false;
    $("compPaperLink").href = p.doi ? ("https://doi.org/" + p.doi) : (p.preprintUrl || "#compCitation");
    if (p.doi || p.preprintUrl) $("compPaperLink").target = "_blank";
    document.title = spec.shortTitle + " · phrenic companion";

    var hashParams = {};
    new URLSearchParams(location.hash.replace(/^#/, "")).forEach(function (v, k) { hashParams[k] = v; });

    var activeState = spec.states[0].id;
    if (hashParams.state && spec.states.some(function (st) { return st.id === hashParams.state; })) activeState = hashParams.state;

    var leverValues = {};
    function applyStateDefaults(stId) {
      var st = spec.states.find(function (s) { return s.id === stId; }) || spec.states[0];
      activeState = st.id;
      spec.levers.forEach(function (lv) {
        if (st.levers && st.levers[lv.k] !== undefined) leverValues[lv.k] = st.levers[lv.k];
        else leverValues[lv.k] = lv.default;
      });
    }
    applyStateDefaults(activeState);
    // Apply any deep-linked lever overrides from URL hash
    spec.levers.forEach(function (lv) {
      if (hashParams[lv.k] !== undefined) {
        if (lv.kind === "check") leverValues[lv.k] = hashParams[lv.k] === "1" || hashParams[lv.k] === "true";
        else if (lv.kind === "range") leverValues[lv.k] = Number(hashParams[lv.k]);
        else leverValues[lv.k] = hashParams[lv.k];
      }
    });

    function buildLeversHtml() {
      return spec.levers.map(function (lv) {
        if (lv.kind === "check") {
          return '<label class="comp-check"><input type="checkbox" data-lv="' + lv.k + '"><span>' + esc(lv.label) + (lv.hint ? '<br><small class="comp-lever-hint">' + esc(lv.hint) + '</small>' : '') + '</span></label>';
        }
        if (lv.kind === "seg") {
          return '<div class="comp-seg-row"><span>' + esc(lv.label) + '</span><div class="comp-seg" data-seg="' + lv.k + '">' +
            lv.options.map(function (o) { return '<button type="button" data-opt="' + esc(o[0]) + '">' + esc(o[1]) + '</button>'; }).join("") +
            '</div></div>';
        }
        return '<div class="comp-lever">' +
          '<div class="comp-lever-top"><label for="lv_' + lv.k + '">' + esc(lv.label) + '</label><span class="comp-lever-val" id="lvv_' + lv.k + '">–</span></div>' +
          '<input id="lv_' + lv.k + '" data-lv="' + lv.k + '" type="range" min="' + lv.min + '" max="' + lv.max + '" step="' + lv.step + '">' +
          (lv.hint ? '<div class="comp-lever-hint">' + esc(lv.hint) + '</div>' : '') +
        '</div>';
      }).join("");
    }

    var stateBtns = spec.states.map(function (st, idx) {
      return '<button type="button" class="comp-state-btn" data-st="' + st.id + '" aria-pressed="' + String(st.id === activeState) + '">' +
        '<span>' + (idx + 1) + '. ' + esc(st.label) + '</span>' +
        (st.fig ? '<span class="comp-fig-tag">' + esc(st.fig) + '</span>' : '') +
      '</button>';
    }).join("");

    var eventsHtml = spec.events && spec.events.length ? (
      '<div class="comp-events">' +
        spec.events.map(function (ev) { return '<button type="button" class="chip-btn" data-cev="' + ev[0] + '">' + esc(ev[1]) + '</button>'; }).join("") +
      '</div>'
    ) : "";

    var links = [];
    if (p.doi) links.push('<a href="https://doi.org/' + encodeURIComponent(p.doi) + '" target="_blank" rel="noopener">DOI: ' + esc(p.doi) + '</a>');
    if (p.preprintUrl) links.push('<a href="' + esc(p.preprintUrl) + '" target="_blank" rel="noopener">Preprint</a>');
    if (p.codeUrl) links.push('<a href="' + esc(p.codeUrl) + '" target="_blank" rel="noopener">Code &amp; package</a>');

    $("compRoot").innerHTML =
      '<div class="comp-head">' +
        '<div class="comp-eyebrow-row"><span class="comp-eyebrow">' + esc(spec.eyebrow) + '</span>' + statusBadge(p) + '</div>' +
        '<h1>' + esc(spec.headline) + '</h1>' +
        '<p class="comp-hook">' + esc(spec.hook) + '</p>' +
      '</div>' +
      '<div class="comp-state-bar">' +
        '<div class="comp-states" role="group" aria-label="Guided paper states">' + stateBtns + '</div>' +
        '<div class="comp-run-ctrls">' +
          '<button type="button" class="btn sm" id="compPause">Pause</button>' +
          '<button type="button" class="btn sm" id="compReset">Reset state</button>' +
        '</div>' +
      '</div>' +
      '<div class="comp-grid">' +
        '<aside class="comp-rail">' +
          '<section class="comp-card"><h2>Paper levers</h2><div class="comp-levers">' + buildLeversHtml() + '</div>' + eventsHtml + '</section>' +
          '<section class="comp-card">' +
            '<h2>' + esc(spec.readoutTitle) + '</h2>' +
            '<div class="comp-metrics" id="compMetrics"></div>' +
            '<div class="comp-anchor" id="compAnchor"></div>' +
            '<div class="comp-cli" id="compCli" hidden><code id="compCliCode"></code><button type="button" id="compCliCopy">Copy</button></div>' +
          '</section>' +
        '</aside>' +
        '<section class="comp-stage">' +
          '<div class="comp-top-row ' + (spec.splitTop ? 'split' : '') + '" id="compTopStage"></div>' +
          '<section class="comp-card comp-plot-card">' +
            '<h2><span id="compChartTitle">' + esc(spec.chartTitle) + '</span><span class="comp-plot-tag" id="compChartTag"></span></h2>' +
            '<div class="comp-canvas-wrap"><canvas id="compMainChart"></canvas></div>' +
            '<p class="comp-takeaway" id="compTakeaway"></p>' +
          '</section>' +
        '</section>' +
      '</div>' +
      '<section class="comp-citation" id="compCitation" aria-label="Paper citation">' +
        '<div class="comp-cit-body">' +
          '<div class="comp-cit-lbl">Citation &amp; paper record</div>' +
          '<p class="comp-cit-text">' + formatCitation(p, true) + '</p>' +
          (links.length ? '<div class="comp-cit-links">' + links.join("") + '</div>' : '') +
        '</div>' +
        '<div class="comp-cit-actions">' +
          '<button type="button" class="btn sm" id="compCopyCit">Copy citation</button>' +
          '<button type="button" class="btn sm" id="compCopyBib">Copy BibTeX</button>' +
          '<span class="comp-copy-msg" id="compCopyMsg"></span>' +
        '</div>' +
      '</section>';

    var paused = false, lastTs = null, lastDraw = 0, dirty = true;
    var ctx = {
      id: spec.id,
      stateId: activeState,
      levers: leverValues,
      topHost: $("compTopStage"),
      chartCanvas: $("compMainChart"),
      metricsHost: $("compMetrics"),
      anchorHost: $("compAnchor"),
      cliWrap: $("compCli"),
      cliCode: $("compCliCode"),
      takeawayEl: $("compTakeaway"),
      chartTitleEl: $("compChartTitle"),
      chartTagEl: $("compChartTag"),
      drawSeriesChart: drawSeriesChart
    };

    function updateHash() {
      var q = new URLSearchParams();
      q.set("state", activeState);
      var st = spec.states.find(function (s) { return s.id === activeState; }) || spec.states[0];
      spec.levers.forEach(function (lv) {
        var def = (st.levers && st.levers[lv.k] !== undefined) ? st.levers[lv.k] : lv.default;
        if (leverValues[lv.k] !== def) q.set(lv.k, lv.kind === "check" ? (leverValues[lv.k] ? "1" : "0") : String(leverValues[lv.k]));
      });
      var h = "#" + q.toString();
      if (h !== location.hash) history.replaceState(null, "", h);
      if (spec.labHash) $("compOpenLab").href = "../" + spec.labHash(ctx);
    }

    function syncInputs() {
      document.querySelectorAll(".comp-state-btn").forEach(function (b) {
        b.setAttribute("aria-pressed", String(b.dataset.st === activeState));
      });
      spec.levers.forEach(function (lv) {
        var v = leverValues[lv.k];
        if (lv.kind === "check") {
          var cb = document.querySelector('input[data-lv="' + lv.k + '"]');
          if (cb) cb.checked = !!v;
        } else if (lv.kind === "seg") {
          document.querySelectorAll('[data-seg="' + lv.k + '"] button').forEach(function (b) {
            b.setAttribute("aria-pressed", String(b.dataset.opt === String(v)));
          });
        } else {
          var el = $("lv_" + lv.k), ve = $("lvv_" + lv.k);
          if (el) el.value = String(v);
          if (ve) ve.textContent = lv.fmt ? lv.fmt(v) : String(v);
        }
      });
      updateHash();
    }

    // Wire events
    document.querySelectorAll(".comp-state-btn").forEach(function (b) {
      b.addEventListener("click", function () {
        applyStateDefaults(b.dataset.st);
        ctx.stateId = activeState;
        syncInputs();
        if (spec.onStateChange) spec.onStateChange(ctx, true);
        dirty = true;
      });
    });
    document.querySelectorAll('input[data-lv]').forEach(function (el) {
      var k = el.dataset.lv;
      var lv = spec.levers.find(function (x) { return x.k === k; });
      el.addEventListener(lv.kind === "check" ? "change" : "input", function () {
        leverValues[k] = lv.kind === "check" ? el.checked : Number(el.value);
        syncInputs();
        if (spec.onLeverChange) spec.onLeverChange(ctx, k);
        dirty = true;
      });
    });
    document.querySelectorAll('[data-seg]').forEach(function (seg) {
      var k = seg.dataset.seg;
      seg.querySelectorAll("button").forEach(function (btn) {
        btn.addEventListener("click", function () {
          leverValues[k] = btn.dataset.opt;
          syncInputs();
          if (spec.onLeverChange) spec.onLeverChange(ctx, k);
          dirty = true;
        });
      });
    });
    document.querySelectorAll("[data-cev]").forEach(function (btn) {
      btn.addEventListener("click", function () {
        if (spec.onEvent) spec.onEvent(ctx, btn.dataset.cev);
        if (paused) { paused = false; lastTs = null; $("compPause").textContent = "Pause"; }
        dirty = true;
      });
    });
    $("compPause").addEventListener("click", function () {
      paused = !paused; lastTs = null;
      $("compPause").textContent = paused ? "Resume" : "Pause";
    });
    $("compReset").addEventListener("click", function () {
      applyStateDefaults(activeState);
      syncInputs();
      if (spec.onStateChange) spec.onStateChange(ctx, true);
      dirty = true;
    });
    $("compCopyCit").addEventListener("click", function () { copyText(formatCitation(p, false), $("compCopyMsg"), "Citation copied"); });
    $("compCopyBib").addEventListener("click", function () { copyText(formatBibtex(spec), $("compCopyMsg"), "BibTeX copied"); });
    $("compCliCopy").addEventListener("click", function () {
      var b = $("compCliCopy");
      copyText($("compCliCode").textContent, null, "");
      b.textContent = "Copied"; setTimeout(function () { b.textContent = "Copy"; }, 1400);
    });

    if (spec.simNotice) {
      var headEl = document.querySelector(".comp-eyebrow-row");
      if (headEl) headEl.insertAdjacentHTML("beforeend", '<span class="comp-status">' + esc(spec.simNotice) + '</span>');
    }
    if (spec.init) spec.init(ctx);
    syncInputs();
    if (spec.onStateChange) spec.onStateChange(ctx, false);
    if (spec.render) spec.render(ctx);

    window.addEventListener("resize", function () { dirty = true; });
    function loop(ts) {
      requestAnimationFrame(loop);
      if (!paused && spec.step) {
        if (lastTs !== null) {
          var dt = Math.min(0.1, (ts - lastTs) / 1000);
          spec.step(ctx, dt);
          dirty = true;
        }
        lastTs = ts;
      }
      if (dirty && ts - lastDraw >= 34) {
        dirty = false; lastDraw = ts;
        if (spec.render) spec.render(ctx);
      }
    }
    requestAnimationFrame(loop);
  }

  root.PhrenicCompanions = {
    register: function (spec) {
      if (!REGISTRY[spec.id]) ORDER.push(spec.id);
      REGISTRY[spec.id] = spec;
    },
    boot: function () {
      var params = new URLSearchParams(location.search);
      var id = params.get("id");
      if (id && REGISTRY[id]) runCompanion(REGISTRY[id]);
      else renderIndex();
    }
  };
})(window);

