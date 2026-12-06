/*
 * 3D anatomy stage on a navy background, shared by every workspace (shell.js moves
 * stage.el into the active one). It is driven by the physics frame from stream.js
 * anatomyFrame() or a snapshot sample:
 *   { t, flow, vol, vFast, vSlow, rc, ab, pmus, pmusPeak, closed, clipped, co2, beatFlash, het, vMid }
 *
 * Model: assets/thorax_v2.glb (Draco geometry, WebP PBR textures; sources in assets/ATTRIBUTION.md).
 * Parts are resolved by node name from NODES below; the exported materials are kept and
 * cloned per node so highlights stay local. The phrenic and vagus tubes carry V = 0 at the
 * neck and 1 at their terminal branches; a small shader patch sends pulses along V. Those
 * pulses are a schematic picture of the model's drive (P_mus and expiratory vagal outflow),
 * not measured nerve activity.
 */
(function (root) {
  "use strict";
  var D2 = root.PhrenicAnatomy2D;
  var SUB = root.PhrenicSubject2D;
  function clamp(x, lo, hi) { return Math.max(lo, Math.min(hi, x)); }

  var MODEL_URL = "assets/thorax_v2.glb", DRACO_PATH = "assets/draco/";
  // Node contract: role (how it moves), tones (which highlights light it), side (+1 patient left).
  var NODES = {
    lung_r: { role: "lung", side: -1, tones: ["air"], layer: "rightLung" },
    lung_l: { role: "lung", side: 1, tones: ["air"], layer: "fullLeftLung" },
    lung_l_cut: { role: "hidden" },
    trachea: { role: "airway", tones: ["air", "co2"] },
    bronchi_l: { role: "tree", side: 1, tones: ["air", "co2"] },
    bronchi_r: { role: "tree", side: -1, tones: ["air", "co2"] },
    pulm_arteries_l: { role: "tree", side: 1 }, pulm_arteries_r: { role: "tree", side: -1 },
    pulm_veins_l: { role: "tree", side: 1 }, pulm_veins_r: { role: "tree", side: -1 },
    pulmonary_trunk: { role: "mediastinum" }, great_arteries: { role: "mediastinum" }, great_veins: { role: "mediastinum" },
    heart: { role: "heart", tones: ["heart"], layer: "heart" },
    coronary_vessels: { role: "coronary", tones: ["heart"] },
    diaphragm: { role: "diaphragm", tones: ["drive"] },
    liver: { role: "liver" },
    phrenic_nerve_l: { role: "phrenic", side: 1, tones: ["drive"] }, phrenic_nerve_r: { role: "phrenic", side: -1, tones: ["drive"] },
    vagus_nerve_l: { role: "vagus", side: 1, tones: ["heart"] }, vagus_nerve_r: { role: "vagus", side: -1, tones: ["heart"] },
    ribs_l: { role: "frame", side: 1, tones: ["belt"], layer: "ribs" }, ribs_r: { role: "frame", side: -1, tones: ["belt"], layer: "ribs" },
    costal_l: { role: "frame", side: 1, tones: ["belt"], layer: "ribs" }, costal_r: { role: "frame", side: -1, tones: ["belt"], layer: "ribs" },
    sternum: { role: "frame", side: 0, tones: ["belt"], layer: "ribs" }, spine_thoracic: { role: "spine", layer: "ribs" }
  };
  var TONE_HEX = { air: 0x01cfba, drive: 0xf5c542, belt: 0x7fb0de, heart: 0xe85d56, co2: 0xb49ae6, alt: 0xf08a5d };
  var CAMERA = { theta: 0.22, phi: 1.5, radius: 5.4 };
  var DEFAULT_LAYERS = { heart: true, ribs: false, fullLeftLung: false, rightLung: true };

  function Anatomy() {
    this.mode = "3d";
    this.layers = Object.assign({}, DEFAULT_LAYERS);
    this.cam = Object.assign({}, CAMERA);
    this.hl = null; this.hoverHl = null; this.callouts = []; this.onCallout = null; this.showLabels = true;
    this.sensors = []; this.subjectScene = "lab"; this.revealHidden = false;
    this.parts = []; this.anchors = {}; this.nodes = {}; this.lastFrame = null; this.lastT = null;
    this.ready = false; this.loaded = false; this.failed = false;
    this.nerve = { phrenic: { uDrive: { value: 0 }, uPhase: { value: 0 }, uGlow: { value: null } },
                   vagus: { uDrive: { value: 0 }, uPhase: { value: 0 }, uGlow: { value: null } } };
    this._buildDOM();
    this._initThree();
    if (this.ready) this._load(); else this.mode = "diagram";
    this._syncMode();
  }
  var P = Anatomy.prototype;

  P._buildDOM = function () {
    var el = document.createElement("div");
    el.className = "anat-stage";
    el.innerHTML =
      '<canvas class="anat-gl" aria-label="3D chest anatomy: lungs, airways, pulmonary vessels, heart, diaphragm and the phrenic and vagus nerves. Drag to rotate, scroll to zoom, double-click to reset."></canvas>' +
      '<svg class="anat-svg" role="img" aria-label="Breathing diagram"></svg>' +
      '<svg class="anat-subject" role="img" aria-label="Virtual subject with active sensors and translucent internal physiology"></svg>' +
      '<svg class="anat-leaders" aria-hidden="true"></svg>' +
      '<div class="anat-callouts"></div>' +
      '<div class="anat-hint">Drag to rotate \u00b7 scroll to zoom \u00b7 double-click to reset</div>' +
      '<div class="anat-loading">Loading anatomy\u2026</div>';
    this.el = el;
    this.canvas = el.querySelector(".anat-gl");
    this.svg = el.querySelector(".anat-svg");
    this.subjectSvg = el.querySelector(".anat-subject");
    this.leaderEl = el.querySelector(".anat-leaders");
    this.calloutEl = el.querySelector(".anat-callouts");
    this.hint = el.querySelector(".anat-hint");
    this.loading = el.querySelector(".anat-loading");
    this.controls = document.createElement("div");
    this.controls.className = "stage-tools";
    this.controls.innerHTML =
      '<button type="button" class="anat-labels" aria-pressed="true">Labels</button>' +
      '<label><input type="checkbox" data-layer="rightLung" checked> Right lung</label>' +
      '<label><input type="checkbox" data-layer="fullLeftLung"> Left lung</label>' +
      '<label><input type="checkbox" data-layer="heart" checked> Heart</label>' +
      '<label><input type="checkbox" data-layer="ribs"> Ribs</label>' +
      '<span class="seg dark sm" role="group" aria-label="Anatomy view"><button type="button" data-anat="3d">3D</button><button type="button" data-anat="subject">Subject</button><button type="button" data-anat="diagram">Diagram</button><button type="button" data-anat="jar">Jar</button></span>' +
      '<button type="button" class="linkbtn anat-reset">Reset</button>';
    this.labelsBtn = this.controls.querySelector(".anat-labels");
    var self = this;
    this.labelsBtn.addEventListener("click", function () { self.setLabels(!self.showLabels); });
    this.controls.querySelectorAll("[data-layer]").forEach(function (cb) {
      cb.addEventListener("change", function () { var l = {}; l[cb.dataset.layer] = cb.checked; self.setLayers(l); });
    });
    this.controls.querySelectorAll("[data-anat]").forEach(function (b) {
      b.addEventListener("click", function () { self.setMode(b.dataset.anat); });
    });
    this.controls.querySelector(".anat-reset").addEventListener("click", function () { self.resetCamera(); });
    if (root.ResizeObserver) new root.ResizeObserver(function () { self.resize(); self.redraw(); }).observe(el);
  };

  // Move the stage into a workspace slot.
  P.attach = function (host) {
    if (this.el.parentNode !== host) { host.appendChild(this.el); host.appendChild(this.controls); }
    this.resize();
    this.redraw();
  };
  P.setMode = function (m) {
    if (m === "3d" && (!this.ready || this.failed)) m = "diagram";
    this.mode = m;
    this._syncMode();
    this.resize();
    this.redraw();
  };
  P.setLayers = function (layers) { Object.assign(this.layers, layers); this._syncMode(); this.redraw(); };
  P.setLabels = function (on) {
    this.showLabels = !!on;
    this.labelsBtn.setAttribute("aria-pressed", String(this.showLabels));
    this._placeCallouts();
    if (this.mode === "subject") this.redraw();
  };
  P.setSensors = function (keys, opts) {
    this.sensors = Array.isArray(keys) ? keys.slice() : [];
    if (opts && opts.scene !== undefined) this.subjectScene = opts.scene || "lab";
    if (opts && opts.revealHidden !== undefined) this.revealHidden = !!opts.revealHidden;
    if (this.mode === "subject") this.redraw();
  };
  // Workspaces without layer controls show the default cutaway: heart and right lung, no ribcage, left lung open.
  P.defaultView = function () { this.layers = Object.assign({}, DEFAULT_LAYERS); this.setMode("3d"); this.resetCamera(); };
  P.resetCamera = function () { this.cam = Object.assign({}, CAMERA); this.redraw(); };
  // Persistent semantic highlight ("air", "drive", "belt", "heart", "co2") or null.
  P.highlight = function (tone) { if (tone !== this.hl) { this.hl = tone || null; this.redraw(); } };
  P.redraw = function () { if (this.lastFrame) this.update(this.lastFrame); };

  P._syncMode = function () {
    var gl = this.mode === "3d" && this.loaded;
    var sub = this.mode === "subject";
    this.canvas.style.display = gl ? "block" : "none";
    this.svg.style.display = (!gl && !sub) ? "block" : "none";
    this.subjectSvg.style.display = sub ? "block" : "none";
    this.hint.style.display = gl ? "" : "none";
    var self = this;
    this.controls.querySelectorAll("[data-layer]").forEach(function (cb) { cb.checked = self.layers[cb.dataset.layer];
      cb.disabled = self.mode === "jar" || self.mode === "subject" || (self.mode === "diagram" && (cb.dataset.layer === "rightLung" || cb.dataset.layer === "fullLeftLung")); });
    this.controls.querySelectorAll("[data-anat]").forEach(function (b) { b.setAttribute("aria-pressed", String(b.dataset.anat === self.mode)); });
    this.controls.querySelector(".anat-reset").disabled = this.mode !== "3d";
    this.labelsBtn.disabled = this.mode !== "3d" && this.mode !== "subject";
    this.loading.style.display = this.mode === "3d" && this.ready && !this.loaded && !this.failed ? "" : "none";
  };

  P._initThree = function () {
    var T3 = root.THREE;
    if (!T3 || !T3.GLTFLoader || !T3.DRACOLoader) return;
    try { this.renderer = new T3.WebGLRenderer({ canvas: this.canvas, antialias: true, alpha: true }); }
    catch (_) { return; }
    this.renderer.setPixelRatio(Math.min(root.devicePixelRatio || 1, 2));
    this.renderer.setClearColor(0x000000, 0);
    this.renderer.outputEncoding = T3.sRGBEncoding;
    this.renderer.toneMapping = T3.ACESFilmicToneMapping;
    this.renderer.toneMappingExposure = 1.15;
    this.scene = new T3.Scene();
    this.camera = new T3.PerspectiveCamera(35, 1, 0.1, 40);
    // Warm key and cool fill, with a teal rim so silhouettes read against navy.
    this.scene.add(new T3.HemisphereLight(0xfff6ea, 0x1c2f48, 0.85));
    var key = new T3.DirectionalLight(0xfff1de, 1.25); key.position.set(3.5, 5, 7.5); this.scene.add(key);
    var fill = new T3.DirectionalLight(0xbcd4ec, 0.45); fill.position.set(-5, 1.5, 4); this.scene.add(fill);
    var rim = new T3.DirectionalLight(0x7fe3d6, 0.7); rim.position.set(-2, 3, -6.5); this.scene.add(rim);
    this.nerve.phrenic.uGlow.value = new T3.Color(TONE_HEX.drive);
    this.nerve.vagus.uGlow.value = new T3.Color(TONE_HEX.heart);

    var self = this, drag = null;
    this.canvas.addEventListener("pointerdown", function (e) { drag = { x: e.clientX, y: e.clientY }; self.canvas.setPointerCapture(e.pointerId); });
    this.canvas.addEventListener("pointermove", function (e) {
      if (!drag) return;
      self.cam.theta -= (e.clientX - drag.x) * 0.008;
      self.cam.phi = clamp(self.cam.phi - (e.clientY - drag.y) * 0.008, 0.35, 2.75);
      drag = { x: e.clientX, y: e.clientY };
      self.redraw();
    });
    var end = function () { drag = null; };
    this.canvas.addEventListener("pointerup", end);
    this.canvas.addEventListener("pointercancel", end);
    // Zoom scales with distance, so each notch or pinch step feels the same near and far.
    this.canvas.addEventListener("wheel", function (e) {
      e.preventDefault();
      var dy = e.deltaY * (e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? 400 : 1) * (e.ctrlKey ? 4 : 1);
      self.cam.radius = clamp(self.cam.radius * Math.exp(clamp(dy, -200, 200) * 0.0016), 2.2, 7.0);
      self.redraw();
    }, { passive: false });
    this.canvas.addEventListener("dblclick", function () { self.resetCamera(); });
    this.ready = true;
  };

  // Travelling pulses along the nerve's V coordinate, added to the exported material's emission.
  function nerveMaterial(src, u) {
    var m = src.clone();
    // A darker resting tone gives the pulses room to read through tone mapping.
    m.color.multiplyScalar(0.55);
    m.toneMapped = false;
    m.onBeforeCompile = function (sh) {
      sh.uniforms.uDrive = u.uDrive; sh.uniforms.uPhase = u.uPhase; sh.uniforms.uGlow = u.uGlow;
      sh.vertexShader = sh.vertexShader
        .replace("#include <common>", "#include <common>\nvarying float vNerveV;")
        .replace("#include <uv_vertex>", "#include <uv_vertex>\nvNerveV = uv.y;");
      sh.fragmentShader = sh.fragmentShader
        .replace("#include <common>", "#include <common>\nvarying float vNerveV;\nuniform float uDrive;\nuniform float uPhase;\nuniform vec3 uGlow;")
        .replace("#include <emissivemap_fragment>", "#include <emissivemap_fragment>\n" +
          "float nerveBand = pow(0.5 + 0.5 * cos(6.2831853 * (vNerveV * 4.0 - uPhase)), 4.0);\n" +
          "totalEmissiveRadiance += uGlow * (0.03 + uDrive * (0.12 + 0.85 * nerveBand));");
    };
    return m;
  }

  P._load = function () {
    var T3 = root.THREE, self = this, loader = new T3.GLTFLoader(), draco = new T3.DRACOLoader();
    draco.setDecoderPath(DRACO_PATH);
    loader.setDRACOLoader(draco);
    loader.load(MODEL_URL, function (gltf) {
      var scene = gltf.scene;
      Object.keys(NODES).forEach(function (name) {
        var node = scene.getObjectByName(name), spec = NODES[name], mats = [];
        if (!node) return;
        node.traverse(function (o) {
          if (!o.isMesh) return;
          var list = Array.isArray(o.material) ? o.material : [o.material];
          var copies = list.map(function (m) { return spec.role === "phrenic" || spec.role === "vagus" ? nerveMaterial(m, self.nerve[spec.role]) : m.clone(); });
          o.material = Array.isArray(o.material) ? copies : copies[0];
          mats = mats.concat(copies);
        });
        self.nodes[name] = node;
        self.parts.push({ name: name, node: node, spec: spec, mats: mats,
          basePos: node.position.clone(), baseScale: node.scale.clone(), baseRot: node.rotation.clone() });
      });
      self.nodes.lung_l_cut && (self.nodes.lung_l_cut.visible = false);
      // Coronary vessels ride on the beating, tilting heart.
      if (self.nodes.heart && self.nodes.coronary_vessels) self.nodes.heart.attach(self.nodes.coronary_vessels);
      self.parts = self.parts.filter(function (e) { return e.spec.role !== "coronary"; });
      self.scene.add(scene);
      scene.updateMatrixWorld(true);
      self.model = scene;
      self._addExtras(scene);
      self.loaded = true;
      draco.dispose();
      self._syncMode();
      self.resize();
      self.redraw();
    }, undefined, function (err) {
      if (root.console) console.warn("Anatomy model failed to load; showing the diagram.", err);
      self.failed = true;
      self.mode = "diagram";
      self._syncMode();
      self.redraw();
    });
  };

  P._box = function (name) {
    var node = this.nodes[name];
    return node ? new root.THREE.Box3().setFromObject(node) : null;
  };
  // World position of the nerve tube where V is close to v.
  P._alongNerve = function (name, v) {
    var node = this.nodes[name], T3 = root.THREE, sum = new T3.Vector3(), n = 0;
    if (!node) return null;
    node.traverse(function (o) {
      if (!o.isMesh || !o.geometry.attributes.uv) return;
      var pos = o.geometry.attributes.position, uv = o.geometry.attributes.uv, p = new T3.Vector3();
      for (var i = 0; i < pos.count; i++) {
        if (Math.abs(uv.getY(i) - v) > 0.02) continue;
        p.fromBufferAttribute(pos, i).applyMatrix4(o.matrixWorld); sum.add(p); n++;
      }
    });
    return n ? sum.multiplyScalar(1 / n) : null;
  };

  // Airflow arrow above the trachea, and anchor points for callouts.
  P._addExtras = function (scene) {
    var T3 = root.THREE, V = T3.Vector3, tb = this._box("trachea"), db = this._box("diaphragm");
    var arrowMat = new T3.MeshStandardMaterial({ color: TONE_HEX.air, roughness: 0.35, emissive: TONE_HEX.air, emissiveIntensity: 0.35, toneMapped: false });
    var arrow = new T3.Group(), cone = new T3.Mesh(new T3.ConeGeometry(0.07, 0.16, 14), arrowMat), shaft = new T3.Mesh(new T3.CylinderGeometry(0.022, 0.022, 0.16, 10), arrowMat);
    shaft.position.y = -0.13; arrow.add(cone, shaft);
    arrow.position.set(tb ? tb.getCenter(new V()).x : 0, tb ? tb.max.y + 0.16 : 1.5, tb ? tb.getCenter(new V()).z : 0.15);
    scene.add(arrow);
    this.arrow = arrow;
    this.anchors.chest = db ? db.getCenter(new V()).add(new V(-0.58, 0.30, 0.53)) : new V(-0.58, -0.5, 0.5);
    this.anchors.mouth = arrow.position.clone().add(new V(0, -0.1, 0.04));
    // Points where each nerve is in view from the front: the neck, and above the heart on the left.
    this.anchors.phrenicR = this._alongNerve("phrenic_nerve_r", 0.12);
    this.anchors.phrenicL = this._alongNerve("phrenic_nerve_l", 0.3);
    this.anchors.vagusL = this._alongNerve("vagus_nerve_l", 0.15);
    this.anchors.vagusR = this._alongNerve("vagus_nerve_r", 0.15);
  };

  P.resize = function () {
    if (!this.ready) return;
    var w = Math.max(180, Math.floor(this.el.clientWidth)), h = Math.max(200, Math.floor(this.el.clientHeight));
    this.renderer.setSize(w, h, false);
    this.camera.aspect = w / h;
    // Keep the whole chest in view on tall, narrow stages.
    this.camera.fov = w / h < 0.8 ? 35 / Math.max(0.55, w / h / 0.8) : 35;
    this.camera.updateProjectionMatrix();
  };

  P._render3D = function (f) {
    var c = this.cam, self = this, hl = this.hoverHl || this.hl, L = this.layers;
    this.camera.position.set(c.radius * Math.sin(c.phi) * Math.sin(c.theta), c.radius * Math.cos(c.phi), c.radius * Math.sin(c.phi) * Math.cos(c.theta));
    this.camera.lookAt(0, 0.25, 0);
    var vf = clamp(f.vFast, 0, 1.2), vs = clamp(f.vSlow, 0, 1.2), rc = clamp(f.rc, -0.35, 0.9), ab = clamp(f.ab, -0.25, 0.95);
    var drive = clamp(f.pmus / Math.max(4, f.pmusPeak || 8), 0, 1.3), fl = f.beatFlash || 0;
    var vagal = clamp(-f.flow / 0.35, 0, 1), trap = f.het > 0.02 ? clamp((vs - vf * 0.6) * 2.2 + f.het * 0.55, 0, 1) : 0;
    var dia = -0.3 * ab;   // diaphragm descent with abdominal displacement (model units, ~14 cm each)

    var dt = this.lastT === null ? 0 : clamp(f.t - this.lastT, 0, 0.1);
    this.lastT = f.t;
    var n = this.nerve;
    n.phrenic.uDrive.value = drive; n.phrenic.uPhase.value = (n.phrenic.uPhase.value + dt * (0.4 + 2.6 * drive)) % 1000;
    n.vagus.uDrive.value = vagal; n.vagus.uPhase.value = (n.vagus.uPhase.value + dt * (0.4 + 2.0 * vagal)) % 1000;

    this.parts.forEach(function (e) {
      var nd = e.node, b = e.baseScale, p = e.basePos, sp = e.spec, em = 0, emHex = 0x000000, s, v = sp.side > 0 ? vs : vf;
      if (sp.layer) nd.visible = !!L[sp.layer];
      switch (sp.role) {
        case "lung":
          s = 1 + 0.2 * v; nd.scale.set(b.x * s, b.y * (1 + 0.1 * v), b.z * s);
          nd.position.y = p.y + 0.35 * dia;
          if (sp.side > 0) { em = 0.25 * trap; emHex = TONE_HEX.co2; }
          break;
        case "tree":
          s = 1 + 0.12 * v; nd.scale.set(b.x * s, b.y * s, b.z * s);
          nd.position.y = p.y + 0.2 * dia;
          if (sp.tones) { em = clamp((f.co2 || 0) / 48, 0, 1) * 0.12; emHex = TONE_HEX.co2; }
          break;
        case "airway":
          if (f.closed) { em = 0.3; emHex = 0xe6edf5; }
          break;
        case "frame":
          if (!nd.visible) break;
          nd.scale.set(b.x * (1 + 0.12 * rc), b.y * (1 + 0.03 * rc), b.z * (1 + 0.16 * rc));
          nd.position.y = p.y + 0.02 * rc;
          if (sp.side === 0) nd.position.z = p.z + 0.04 * rc;
          else nd.position.x = p.x + sp.side * 0.03 * rc;
          break;
        case "diaphragm":
          nd.position.y = p.y + dia;
          nd.scale.set(b.x * (1 + 0.05 * ab), b.y * clamp(1 - 0.3 * ab, 0.6, 1.2), b.z * (1 + 0.05 * ab));
          em = 0.22 * drive; emHex = TONE_HEX.drive;
          break;
        case "liver": nd.position.y = p.y + dia; break;
        case "mediastinum": nd.position.y = p.y + 0.25 * dia; break;
        case "heart":
          s = 1 + 0.05 * fl; nd.scale.set(b.x * s, b.y * s, b.z * s);
          nd.rotation.z = e.baseRot.z + clamp((f.vol - f.vMid) * 0.18, -0.2, 0.2);
          nd.position.y = p.y + 0.4 * dia;
          em = 0.35 * fl; emHex = 0xeb4535;
          break;
      }
      if (hl && sp.tones && sp.tones.indexOf(hl) >= 0 && sp.role !== "phrenic" && sp.role !== "vagus") {
        em = Math.max(em, sp.role === "lung" ? 0.18 : 0.4); emHex = TONE_HEX[hl];
      }
      if (sp.role === "phrenic" || sp.role === "vagus") {
        // Highlighting a nerve's tone lifts its glow; the shader adds the pulses.
        em = hl && sp.tones.indexOf(hl) >= 0 ? 0.35 : 0; emHex = TONE_HEX[sp.tones[0]];
      }
      e.mats.forEach(function (m) { if (m.emissive) { m.emissive.setHex(emHex); m.emissiveIntensity = em; } });
    });
    if (this.nodes.lung_l_cut) this.nodes.lung_l_cut.visible = false;

    var a = this.arrow;
    a.visible = Math.abs(f.flow) >= 0.03;
    if (a.visible) { a.rotation.z = f.flow > 0 ? Math.PI : 0; a.scale.set(0.9, clamp(0.6 + Math.abs(f.flow), 0.6, 1.35), 0.9); }
    this.renderer.render(this.scene, this.camera);
  };

  // ------------------------------------------------------------------
  // Callouts: labelled points pinned to anatomy, with optional hover and click handlers.
  //   { id, label, sub, tone, at: node or anchor name, rel: [x, y, z] box-relative, side: "left" | "right", dy }
  // ------------------------------------------------------------------
  P.setCallouts = function (list, onCallout) {
    var self = this;
    this.hoverHl = null;
    this.callouts = list || [];
    this.onCallout = onCallout || null;
    this.calloutEl.innerHTML = "";
    this.callouts.forEach(function (c) {
      var dot = document.createElement("span"), chip = document.createElement(onCallout ? "button" : "span");
      dot.className = "c-dot tone-" + c.tone;
      chip.className = "c-chip tone-" + c.tone + (onCallout ? " interactive" : "");
      if (onCallout) chip.type = "button";
      chip.innerHTML = '<span class="c-label">' + c.label + '</span>' + (c.sub ? '<span class="c-sub">' + c.sub + '</span>' : "");
      [dot, chip].forEach(function (el) {
        el.addEventListener("pointerenter", function () { self.hoverHl = c.tone; self.redraw(); if (self.onCallout) self.onCallout("enter", c); });
        el.addEventListener("pointerleave", function () { self.hoverHl = null; self.redraw(); if (self.onCallout) self.onCallout("leave", c); });
        el.addEventListener("click", function () { if (self.onCallout) self.onCallout("click", c); });
      });
      self.calloutEl.appendChild(dot); self.calloutEl.appendChild(chip);
      c.dotEl = dot; c.chipEl = chip;
    });
    this.redraw();
  };

  // Anchors use the rest pose, cached once the model has loaded.
  P._anchor = function (c) {
    if (this.anchors[c.at]) return this.anchors[c.at].clone();
    if (c.point) return c.point.clone();
    var box = this._box(c.at);
    if (!box) return null;
    var T3 = root.THREE, ctr = box.getCenter(new T3.Vector3()), half = box.getSize(new T3.Vector3()).multiplyScalar(0.5), r = c.rel || [0, 0, 0];
    c.point = ctr.add(new T3.Vector3(r[0] * half.x, r[1] * half.y, r[2] * half.z));
    return c.point.clone();
  };

  P._placeCallouts = function () {
    var show = this.mode === "3d" && this.loaded && this.callouts.length && this.showLabels;
    this.calloutEl.style.display = this.leaderEl.style.display = show ? "" : "none";
    if (!show) return;
    var w = this.el.clientWidth, h = this.el.clientHeight, narrow = w < 460, lines = "", self = this;
    this.leaderEl.setAttribute("viewBox", "0 0 " + w + " " + h);
    var placed = [];
    this.callouts.forEach(function (c) {
      var p = self._anchor(c), visible = !!p && !(c.at === "heart" && !self.layers.heart);
      var v = visible ? p.project(self.camera) : null, sx = v ? (v.x * 0.5 + 0.5) * w : 0, sy = v ? (-v.y * 0.5 + 0.5) * h : 0;
      // Hide callouts whose anchor is off screen or behind the camera (when zoomed in close).
      if (v && (v.z > 1 || sx < 4 || sx > w - 4 || sy < 4 || sy > h - 4)) visible = false;
      c.dotEl.style.display = c.chipEl.style.display = visible ? "" : "none";
      if (!visible) return;
      var cw = c.chipEl.offsetWidth, ch = c.chipEl.offsetHeight, side = c.side || (sx < w / 2 ? "left" : "right");
      var lx = side === "left" ? (narrow ? Math.max(6, sx - cw - 34) : 14) : (narrow ? Math.min(w - cw - 6, sx + 34) : w - cw - 14);
      var ly = clamp(sy + (c.dy || 0) - ch / 2, 8, h - ch - 28);
      var preferred = ly, maxY = Math.max(8, h - ch - 28);
      function free(y) { return !placed.some(function (r) { return lx < r.x + r.w + 4 && lx + cw + 4 > r.x && y < r.y + r.h + 4 && y + ch + 4 > r.y; }); }
      for (var step = 1; !free(ly) && step < 30; step++) {
        ly = clamp(preferred + (step % 2 ? 1 : -1) * Math.ceil(step / 2) * (ch + 6), 8, maxY);
      }
      placed.push({x: lx, y: ly, w: cw, h: ch});
      c.dotEl.style.transform = "translate(" + (sx - 5).toFixed(1) + "px," + (sy - 5).toFixed(1) + "px)";
      c.chipEl.style.transform = "translate(" + lx.toFixed(1) + "px," + ly.toFixed(1) + "px)";
      var ex = side === "left" ? lx + cw : lx, ey = ly + ch / 2;
      lines += '<polyline class="tone-' + c.tone + '" points="' + sx.toFixed(1) + ',' + sy.toFixed(1) + ' ' + (ex + (side === "left" ? 12 : -12)).toFixed(1) + ',' + ey.toFixed(1) + ' ' + ex.toFixed(1) + ',' + ey.toFixed(1) + '"/>';
    });
    this.leaderEl.innerHTML = lines;
  };

  P.update = function (f) {
    if (!f) return;
    this.lastFrame = f;
    if (this.mode === "3d" && this.loaded) this._render3D(f);
    else if (this.mode === "subject" && (SUB || root.PhrenicSubject2D)) (SUB || root.PhrenicSubject2D).draw(this.subjectSvg, f, { scene: this.subjectScene, sensors: this.sensors, showLabels: this.showLabels, revealHidden: this.revealHidden });
    else if (D2) D2[this.mode === "jar" ? "jar" : "diagram"](this.svg, f, this.layers);
    this._placeCallouts();
  };

  // Plain name for the current breathing phase.
  Anatomy.phaseOf = function (f) {
    if (!f) return "pause";
    if (f.closed && f.pmus > 0.4) return "occluded";
    if (f.closed) return "closed";
    if (f.flow > 0.03) return "in";
    if (f.flow < -0.03) return "out";
    return "pause";
  };

  root.PhrenicAnatomy = Anatomy;
})(window);
