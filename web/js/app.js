import * as THREE from "three";
import { OrbitControls } from "../vendor/OrbitControls.js";

const { RE, WE, D2R, R2D } = VP;
const CONFIGS = {};            // name -> {name, note, shells}; filled from constellations/*.json and user-loaded files
const KM = 1 / 1000;                                   // scene unit = 1000 km
const SHELL_COLORS = ["#4cc9f0", "#f9c74f", "#f72585", "#90be6d", "#b388ff", "#ff9f43", "#2ee6d6", "#e0e0e0", "#ff6b6b", "#5e81f4", "#c1e1a6", "#d4a5ff"];
const PRESETS = { Bengaluru: [13.03, 77.57], "New Delhi": [28.61, 77.21], "Port Blair": [11.62, 92.73], Singapore: [1.35, 103.8],
  London: [51.5, -0.12], "New York": [40.7, -74], Sydney: [-33.9, 151.2], "Equator (0°, 0°)": [0, 0], Svalbard: [78.2, 15.6], "South Pole": [-89.9, 0], Custom: null };
const HEAT = ["#6b1d1d", "#9a3412", "#c2410c", "#d97706", "#3b6fd6", "#3b82f6", "#38a3e8", "#2dbfc4", "#2ccf9a", "#2ad06e", "#3ddc84", "#6ee77a", "#a3f07a"];
const $ = (id) => document.getElementById(id);

// ------------------------------------------------------------------ state
const S = { cname: "", sel: [], enabled: [], lat: 13.03, lon: 77.57, mask: 10, t: 0, playing: false, speed: 300,
            el: null, map: [], opts: { orbits: true, links: true, heat: true }, day: null };

// ------------------------------------------------------------------ land / textures
const land = await (await fetch("data/land.json")).json();
// unwrap longitudes across the antimeridian; rings that enclose a pole (Antarctica) are closed via the pole
const LAND = land.map((ring) => {
  const out = [ring[0].slice()];
  for (let i = 1; i < ring.length; i++) { let [lo, la] = ring[i]; const prev = out[i - 1][0]; while (lo - prev > 180) lo -= 360; while (prev - lo > 180) lo += 360; out.push([lo, la]); }
  const a = out[0], b = out[out.length - 1];
  if (Math.abs(b[0] - a[0]) > 180) { const pole = a[1] < 0 ? -90 : 90; out.push([b[0], pole], [a[0], pole]); }
  return out;
});
function drawWorld(ctx, w, h, ocean, landc) {
  ctx.fillStyle = ocean; ctx.fillRect(0, 0, w, h);
  ctx.strokeStyle = "rgba(255,255,255,.07)"; ctx.lineWidth = 1; ctx.beginPath();
  for (let lo = -180; lo <= 180; lo += 30) { const x = (lo + 180) / 360 * w; ctx.moveTo(x, 0); ctx.lineTo(x, h); }
  for (let la = -60; la <= 60; la += 30) { const y = (90 - la) / 180 * h; ctx.moveTo(0, y); ctx.lineTo(w, y); }
  ctx.stroke();
  ctx.fillStyle = landc; ctx.strokeStyle = "rgba(255,255,255,.35)"; ctx.lineWidth = 0.6;
  for (const ring of LAND) for (const off of [-360, 0, 360]) {
    ctx.beginPath();
    ring.forEach(([lo, la], i) => { const x = (lo + off + 180) / 360 * w, y = (90 - la) / 180 * h; i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
    ctx.closePath(); ctx.fill(); ctx.stroke();
  }
}
const earthCanvas = document.createElement("canvas"); earthCanvas.width = 2048; earthCanvas.height = 1024;
drawWorld(earthCanvas.getContext("2d"), 2048, 1024, "#10294d", "#24504a");
const baseMap = document.createElement("canvas"); baseMap.width = 720; baseMap.height = 360;
drawWorld(baseMap.getContext("2d"), 720, 360, "#0e2342", "#2a4a48");

function dotTexture() {
  const c = document.createElement("canvas"); c.width = c.height = 64; const g = c.getContext("2d");
  g.beginPath(); g.arc(32, 32, 28, 0, 7); g.fillStyle = "#fff"; g.fill();
  return new THREE.CanvasTexture(c);
}

// ------------------------------------------------------------------ three.js scene (ECI, y-up: three = (x, z, -y))
const glEl = $("gl");
const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2)); glEl.appendChild(renderer.domElement);
const scene = new THREE.Scene(); scene.background = new THREE.Color(0x070b16);
const camera = new THREE.PerspectiveCamera(40, 1, 0.5, 400);
const controls = new OrbitControls(camera, renderer.domElement);
controls.enableDamping = true; controls.minDistance = 9; controls.maxDistance = 60; controls.enablePan = false;

const earth = new THREE.Mesh(new THREE.SphereGeometry(RE * KM, 96, 48),
  new THREE.MeshBasicMaterial({ map: Object.assign(new THREE.CanvasTexture(earthCanvas), { anisotropy: 4, colorSpace: THREE.SRGBColorSpace }) }));
scene.add(earth);
scene.add(new THREE.Mesh(new THREE.SphereGeometry(RE * KM * 1.015, 64, 32),
  new THREE.MeshBasicMaterial({ color: 0x4cc9f0, transparent: true, opacity: 0.07, side: THREE.BackSide })));
const marker = new THREE.Mesh(new THREE.SphereGeometry(0.07, 16, 12), new THREE.MeshBasicMaterial({ color: 0xff4d4d }));
earth.add(marker);

const dot = dotTexture();
const satPts = new THREE.Points(new THREE.BufferGeometry(), new THREE.PointsMaterial({ size: 5, sizeAttenuation: false, vertexColors: true, map: dot, alphaTest: 0.4, transparent: true }));
const visPts = new THREE.Points(new THREE.BufferGeometry(), new THREE.PointsMaterial({ size: 10, sizeAttenuation: false, color: 0xffffff, map: dot, alphaTest: 0.4, transparent: true, depthTest: false }));
const links = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0x3ddc84, transparent: true, opacity: 0.55 }));
satPts.frustumCulled = visPts.frustumCulled = links.frustumCulled = false; visPts.renderOrder = 5;
scene.add(satPts, visPts, links);
let rings = null;

function resize() {
  const w = glEl.clientWidth, h = glEl.clientHeight; renderer.setSize(w, h); camera.aspect = w / h; camera.updateProjectionMatrix();
}
new ResizeObserver(resize).observe(glEl);

const e2t = (x, y, z) => [x * KM, z * KM, -y * KM];     // ECI/ECEF km -> three units
function ecefToEci(p, g) { const c = Math.cos(g), s = Math.sin(g); return [p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2]]; }
function userECEF() { const u = VP.userFrame(S.lat, S.lon).up; return u.map((c) => c * RE); }

function rebuildScene() {
  const el = S.el;
  const col = new Float32Array(3 * el.N);
  for (let i = 0; i < el.N; i++) { const c = new THREE.Color(SHELL_COLORS[S.map[el.shell[i]] % SHELL_COLORS.length]); col.set([c.r, c.g, c.b], 3 * i); }
  satPts.geometry.dispose(); satPts.geometry = new THREE.BufferGeometry();
  satPts.geometry.setAttribute("position", new THREE.BufferAttribute(new Float32Array(3 * el.N), 3));
  satPts.geometry.setAttribute("color", new THREE.BufferAttribute(col, 3));
  if (rings) { scene.remove(rings); rings.children.forEach((l) => l.geometry.dispose()); }
  rings = new THREE.Group();
  el.planes.forEach((p) => {
    const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(new Float32Array(3 * 97), 3));
    rings.add(new THREE.Line(g, new THREE.LineBasicMaterial({ color: SHELL_COLORS[S.map[p.shell] % SHELL_COLORS.length], transparent: true, opacity: 0.28 })));
  });
  scene.add(rings);
}

function updateScene() {
  const el = S.el, t = S.t, g = WE * t;
  earth.rotation.y = g;
  const eci = VP.propagateECI(el, t), ecef = VP.toECEF(eci, t), view = VP.userView(ecef, S.lat, S.lon, S.mask);
  const pa = satPts.geometry.attributes.position.array;
  for (let i = 0; i < el.N; i++) pa.set(e2t(eci.x[3 * i], eci.x[3 * i + 1], eci.x[3 * i + 2]), 3 * i);
  satPts.geometry.attributes.position.needsUpdate = true;
  const ue = userECEF(), uEci = ecefToEci(ue, g), uT = e2t(...uEci);
  const vp = new Float32Array(3 * view.nvis), lp = new Float32Array(6 * view.nvis);
  view.sats.forEach((s, k) => {
    const p = e2t(eci.x[3 * s.i], eci.x[3 * s.i + 1], eci.x[3 * s.i + 2]); vp.set(p, 3 * k); lp.set(uT, 6 * k); lp.set(p, 6 * k + 3);
  });
  visPts.geometry.setAttribute("position", new THREE.BufferAttribute(vp, 3));
  links.geometry.setAttribute("position", new THREE.BufferAttribute(lp, 3));
  links.visible = S.opts.links; rings.visible = S.opts.orbits;
  if (S.opts.orbits) {
    el.planes.forEach((p, k) => {
      const O = p.raan0 + p.raanDot * t, co = Math.cos(O), so = Math.sin(O), ci = Math.cos(p.inc), si = Math.sin(p.inc);
      const arr = rings.children[k].geometry.attributes.position.array;
      const w = p.argp0 + p.argpDot * t, e = p.ecc;
      for (let j = 0; j <= 96; j++) {
        const nu = 2 * Math.PI * j / 96, u = w + nu, r = p.a * (1 - e * e) / (1 + e * Math.cos(nu)), cu = Math.cos(u), su = Math.sin(u);
        arr.set(e2t(r * (co * cu - so * su * ci), r * (so * cu + co * su * ci), r * su * si), 3 * j);
      }
      rings.children[k].geometry.attributes.position.needsUpdate = true;
    });
  }
  const m = userECEF(); marker.position.set(...e2t(m[0], m[1], m[2]).map((c) => c * 1.01));
  return { view, ecef };
}

// ------------------------------------------------------------------ 2D panels
const skyC = $("sky"), mapC = $("map"), dayC = $("day");
function drawSky(view) {
  const c = skyC.getContext("2d"), W = skyC.width, cx = W / 2, R = W / 2 - 22; c.clearRect(0, 0, W, W);
  c.strokeStyle = "#26304d"; c.fillStyle = "#8793b3"; c.font = "10px system-ui"; c.textAlign = "center";
  [0, 30, 60].forEach((e) => { c.beginPath(); c.arc(cx, cx, R * (90 - e) / 90, 0, 7); c.stroke(); if (e) c.fillText(e + "°", cx + 2, cx - R * (90 - e) / 90 + 10); });
  c.beginPath(); c.moveTo(cx - R, cx); c.lineTo(cx + R, cx); c.moveTo(cx, cx - R); c.lineTo(cx, cx + R); c.stroke();
  c.fillText("N", cx, cx - R - 6); c.fillText("S", cx, cx + R + 13); c.fillText("E", cx + R + 11, cx + 3); c.fillText("W", cx - R - 11, cx + 3);
  c.setLineDash([3, 3]); c.strokeStyle = "#ff6b6b55"; c.beginPath(); c.arc(cx, cx, R * (90 - S.mask) / 90, 0, 7); c.stroke(); c.setLineDash([]);
  for (const s of view.sats) {
    const r = R * (90 - s.el) / 90, x = cx + r * Math.sin(s.az * D2R), y = cx - r * Math.cos(s.az * D2R);
    c.beginPath(); c.arc(x, y, 7, 0, 7); c.fillStyle = SHELL_COLORS[S.map[S.el.shell[s.i]] % SHELL_COLORS.length]; c.fill(); c.strokeStyle = "#000"; c.lineWidth = 1; c.stroke();
  }
}

const GRID = (() => { const la = [], lo = [], d = 4; for (let a = -88; a <= 88; a += d) for (let b = -178; b <= 178; b += d) { la.push(a); lo.push(b); } return { la, lo, d }; })();
let lastHeat = 0;
function drawMap(view, ecef) {
  const c = mapC.getContext("2d"), W = mapC.width, H = mapC.height;
  c.drawImage(baseMap, 0, 0);
  if (S.opts.heat) {
    if (performance.now() - lastHeat > 120 || !drawMap.cache) { drawMap.cache = VP.nvisGrid(ecef.pos, GRID.la, GRID.lo, S.mask); lastHeat = performance.now(); }
    const n = drawMap.cache, cw = GRID.d / 360 * W, ch = GRID.d / 180 * H; c.globalAlpha = 0.5;
    for (let i = 0; i < n.length; i++) { c.fillStyle = HEAT[Math.min(n[i], 12)]; c.fillRect((GRID.lo[i] + 180) / 360 * W - cw / 2, (90 - GRID.la[i]) / 180 * H - ch / 2, cw + 0.5, ch + 0.5); }
    c.globalAlpha = 1;
  }
  const vis = new Set(view.sats.map((s) => s.i)), N = S.el.N;
  for (let i = 0; i < N; i++) {
    const x = ecef.pos[3 * i], y = ecef.pos[3 * i + 1], z = ecef.pos[3 * i + 2], r = Math.hypot(x, y, z);
    const px = (Math.atan2(y, x) * R2D + 180) / 360 * W, py = (90 - Math.asin(z / r) * R2D) / 180 * H;
    c.beginPath(); c.arc(px, py, vis.has(i) ? 3.6 : 2.2, 0, 7); c.fillStyle = vis.has(i) ? "#fff" : SHELL_COLORS[S.map[S.el.shell[i]] % SHELL_COLORS.length]; c.fill();
    if (vis.has(i)) { c.strokeStyle = "#000"; c.lineWidth = 1; c.stroke(); }
  }
  const ux = (S.lon + 180) / 360 * W, uy = (90 - S.lat) / 180 * H;
  c.strokeStyle = "#ff4d4d"; c.lineWidth = 2; c.beginPath(); c.arc(ux, uy, 7, 0, 7); c.moveTo(ux - 11, uy); c.lineTo(ux + 11, uy); c.moveTo(ux, uy - 11); c.lineTo(ux, uy + 11); c.stroke();
}
$("legend").innerHTML = "satellites in view: " + HEAT.map((h, i) => `<i style="background:${h}"></i>${i === 0 || i === 3 || i === 4 || i === 12 ? (i === 12 ? "12+" : i) : ""}`).join("") + " <span style='margin-left:8px'>(red/orange = fewer than 4)</span>";

function computeDay() {
  const dt = 300, n = 86400 / dt + 1, nv = [], pd = []; let ok = 0;
  for (let k = 0; k < n; k++) {
    const t = k * dt, v = VP.userView(VP.toECEF(VP.propagateECI(S.el, t), t), S.lat, S.lon, S.mask);
    nv.push(v.nvis); pd.push(v.pdop); if (v.nvis >= 4 && v.pdop <= 6) ok++;
  }
  S.day = { dt, nv, pd, avail: 100 * ok / n, min: Math.min(...nv), mean: nv.reduce((a, b) => a + b, 0) / n };
  $("avail").textContent = `Availability (N≥4 & PDOP≤6): ${S.day.avail.toFixed(1)} %  ·  satellites in view: min ${S.day.min}, mean ${S.day.mean.toFixed(1)}  ·  (mask ${S.mask}°)`;
}
function drawDay() {
  if (!S.day) return;
  const c = dayC.getContext("2d"), W = dayC.width, H = dayC.height, L = 30, R = 30, T = 8, B = 18, w = W - L - R, h = H - T - B, { nv, pd, dt } = S.day;
  c.clearRect(0, 0, W, H); c.font = "10px system-ui"; c.textBaseline = "middle";
  const nmax = Math.max(14, ...nv), X = (k) => L + w * k / (nv.length - 1), Yn = (v) => T + h * (1 - v / nmax), Yp = (v) => T + h * (1 - Math.min(v, 8) / 8);
  c.strokeStyle = "#26304d"; c.fillStyle = "#8793b3"; c.textAlign = "right";
  for (let v = 0; v <= nmax; v += 4) { c.beginPath(); c.moveTo(L, Yn(v)); c.lineTo(W - R, Yn(v)); c.stroke(); c.fillText(v, L - 4, Yn(v)); }
  c.textAlign = "left"; c.fillStyle = "#f9c74f"; c.fillText("PDOP", W - R + 3, Yp(6)); c.fillText("8", W - R + 3, Yp(8)); c.fillText("0", W - R + 3, Yp(0));
  c.textAlign = "center"; c.fillStyle = "#8793b3"; for (let hh = 0; hh <= 24; hh += 4) c.fillText(hh + "h", L + w * hh / 24, H - 7);
  c.fillStyle = "#ff6b6b22"; c.fillRect(L, Yn(4), w, Yn(0) - Yn(4));      // N<4 zone
  c.strokeStyle = "#4cc9f0"; c.lineWidth = 1.6; c.beginPath(); nv.forEach((v, k) => (k ? c.lineTo(X(k), Yn(v)) : c.moveTo(X(k), Yn(v)))); c.stroke();
  c.strokeStyle = "#f9c74f"; c.lineWidth = 1.2; c.beginPath(); let pen = false;
  pd.forEach((v, k) => { if (isNaN(v)) { pen = false; return; } pen ? c.lineTo(X(k), Yp(v)) : c.moveTo(X(k), Yp(v)); pen = true; }); c.stroke();
  c.setLineDash([4, 3]); c.strokeStyle = "#f9c74f88"; c.beginPath(); c.moveTo(L, Yp(6)); c.lineTo(W - R, Yp(6)); c.stroke(); c.setLineDash([]);
  const tx = L + w * S.t / 86400; c.strokeStyle = "#fff"; c.lineWidth = 1.2; c.beginPath(); c.moveTo(tx, T); c.lineTo(tx, T + h); c.stroke();
}

const fmt = (v, d = 2) => (isNaN(v) ? "—" : v.toFixed(d));
function drawTelemetry(v) {
  const best = v.sats.length ? Math.max(...v.sats.map((s) => s.el)) : NaN, ok = v.nvis >= 4 && v.pdop <= 6;
  const kv = (lab, val, cls = "") => `<div class="kv"><b class="${cls}">${val}</b><span>${lab}</span></div>`;
  $("telemetry").innerHTML = kv("satellites in view", v.nvis, v.nvis >= 4 ? "good" : "bad") + kv("PDOP", fmt(v.pdop), ok ? "good" : "bad") + kv("HDOP / VDOP", `${fmt(v.hdop)} / ${fmt(v.vdop)}`)
    + kv("TDOP", fmt(v.tdop)) + kv("max |Doppler| L1", fmt(v.maxDopplerHz / 1e3, 1) + " kHz") + kv("best elevation", fmt(best, 1) + "°");
  const list = [...v.sats].sort((a, b) => b.el - a.el);
  $("satlist").innerHTML = list.map((s) => { const sh = S.el.shells[S.el.shell[s.i]].name;
    return `<div><span class="dot" style="background:${SHELL_COLORS[S.map[S.el.shell[s.i]] % SHELL_COLORS.length]}"></span>${sh}-${String(s.i).padStart(3, "0")}<span class="e">el ${s.el.toFixed(0)}° az ${s.az.toFixed(0)}°</span></div>`; }).join("") || "<span class='muted'>none above the mask</span>";
}

// ------------------------------------------------------------------ UI wiring
function setConstellation(names) {          // names: one or several config names -> combined into one constellation
  names = (Array.isArray(names) ? names : [names]).filter((n) => CONFIGS[n]);      // an empty selection is allowed
  const bySys = new Map(); for (const n of names) bySys.set(CONFIGS[n].system || CONFIGS[n].name, n); names = [...bySys.values()];     // at most one variant per system (later wins)
  S.sel = names; S.cname = names.length ? names.join(" + ") : "no constellation selected";
  const all = names.flatMap((n) => CONFIGS[n].shells);
  S.enabled = all.map(() => true); S.allShells = all;
  const note = !names.length ? "Nothing selected — pick a constellation above (the globe, skyplot and DOP readouts stay empty)." : names.length === 1 ? CONFIGS[names[0]].note : "Combined: one ideal receiver using every satellite with one mask; inter-system clock biases are ignored.";
  $("cnote").textContent = note; $("cnote").title = note;
  renderConList();
  $("shellcount").textContent = `(${all.length})`;
  $("shells").innerHTML = all.map((s, i) => `<label><input type="checkbox" data-i="${i}" checked><span class="dot" style="background:${SHELL_COLORS[i % SHELL_COLORS.length]}"></span>${s.name} — ${s.custom ? s.custom.length : s.keep ? s.keep.length + ' of ' + s.P + ' planes × ' + s.S + ' = ' + VP.shellCount(s) : s.P + '×' + s.S + ' = ' + s.P * s.S} sats @ ${s.h} km, ${s.inc == null ? VP.ssoInclinationDeg(s.h).toFixed(1) + "° (sun-sync)" : s.inc + "°"}</label>`).join("");
  $("shells").querySelectorAll("input").forEach((cb) => cb.onchange = () => { S.enabled[+cb.dataset.i] = cb.checked; rebuildConstellation(); });
  rebuildConstellation();
}
const satCount = (c) => c.shells.reduce((k, s) => k + VP.shellCount(s), 0);
const esc = (t) => String(t).replace(/&/g, "&amp;").replace(/"/g, "&quot;").replace(/</g, "&lt;");
function renderConList() {
  const bySys = {};                                     // group -> system -> [config names]
  for (const [k, c] of Object.entries(CONFIGS)) { const g = c.group || "Custom (loaded files)", sys = c.system || c.name; ((bySys[g] ||= {})[sys] ||= []).push(k); }
  const order = ["LEO PNT designs", "Global GNSS (MEO)", "Regional (GEO/IGSO)"], keys = [...order.filter((g) => bySys[g]), ...Object.keys(bySys).filter((g) => !order.includes(g))];
  const stateRank = (k) => { const s = (CONFIGS[k].state || "").toLowerCase(); return /^(design|proposed|in service)/.test(s) ? 0 : s.startsWith("current") ? 1 : /^(phase|planned)/.test(s) ? 2 : 3; };
  $("conlist").innerHTML = keys.map((g) => `<div class="grp"><div class="gl">${g}</div>` + Object.entries(bySys[g]).map(([sys, names]) =>
    `<div class="sysrow"><span class="sysname">${esc(sys)}</span><span class="pills">` + names.sort((x, y) => stateRank(x) - stateRank(y)).map((k) => { const c = CONFIGS[k], on = S.sel.includes(k);
      const label = c.state ? c.state.replace(/ \(.*\)$/, "") : "on", n = satCount(c);
      return `<button type="button" class="chip st-${stateRank(k)}${on ? " on" : ""}" data-n="${esc(k)}" aria-pressed="${on}" title="${esc(c.note)}"><span class="nm">${esc(label)}</span><span class="ct">${n}</span></button>`; }).join("") + "</span></div>").join("") + "</div>").join("");
  $("conlist").querySelectorAll(".chip").forEach((b) => {
    b.onclick = (e) => { if (e.detail > 1) return;                       // second click of a double-click is handled by ondblclick
      const k = b.dataset.n, sysOf = (n) => CONFIGS[n].system || CONFIGS[n].name;
      // one variant per system: design / current / planned of the SAME system describe the same satellites, so selecting one replaces the others (no double counting)
      const on = S.sel.includes(k) ? S.sel.filter((x) => x !== k) : [...S.sel.filter((x) => sysOf(x) !== sysOf(k)), k]; setConstellation(on); };
    b.ondblclick = () => setConstellation([b.dataset.n]);
  });
  const total = S.sel.reduce((n, k) => n + satCount(CONFIGS[k]), 0), all = Object.keys(CONFIGS), pick = (f) => all.filter((k) => f(CONFIGS[k]));
  $("consum").innerHTML = `<span class="cnt"><b>${S.sel.length}</b> selected · <b>${total}</b> satellites</span><span class="qs"><a href="#" id="qAll">all design</a><a href="#" id="qCur">all current</a><a href="#" id="qClr">clear</a></span>`;
  const gnss = (c) => c.group === "Global GNSS (MEO)" || c.group === "Regional (GEO/IGSO)";
  $("qAll").onclick = (e) => { e.preventDefault(); setConstellation(pick((c) => gnss(c) && /^design/.test(c.state || ""))); };
  $("qCur").onclick = (e) => { e.preventDefault(); setConstellation(pick((c) => gnss(c) && (c.state || "").startsWith("current"))); };
  $("qClr").onclick = (e) => { e.preventDefault(); setConstellation([]); };
}
function rebuildConstellation() {
  const idx = S.allShells.map((_, i) => i).filter((i) => S.enabled[i]);
  S.map = idx; S.el = VP.build(idx.map((i) => S.allShells[i]));
  rebuildScene(); fitCamera(); S.day = null; dayDirty = true; drawMap.cache = null;
}
let dayDirty = true;
let fitted = 0;
function fitCamera() {      // frame the outermost orbit (LEO ~ 22 units, GPS/GEO need further out)
  const want = (S.el.N ? Math.max(...S.el.a) : 7800) * KM * 3.1 * Math.max(1, 1 / camera.aspect), d = camera.position.length();
  if (d > 0 && (!fitted || Math.abs(d - want) > 0.45 * want)) camera.position.multiplyScalar(want / d);
  fitted = 1; controls.maxDistance = Math.max(60, want * 1.6);
}

function setLocation(lat, lon, fromUi) {
  S.lat = Math.max(-90, Math.min(90, lat)); S.lon = ((lon + 540) % 360) - 180;
  $("lat").value = S.lat.toFixed(2); $("lon").value = S.lon.toFixed(2);
  const m = Object.entries(PRESETS).find(([, v]) => v && Math.abs(v[0] - S.lat) < 0.01 && Math.abs(v[1] - S.lon) < 0.01);
  $("preset").value = m ? m[0] : "Custom"; dayDirty = true;
}

function showMsg(text, bad) { const m = $("msg"); m.textContent = text; m.className = bad ? "bad" : ""; m.hidden = !text; clearTimeout(showMsg.t); if (text && !bad) showMsg.t = setTimeout(() => (m.hidden = true), 4000); }
function addConfig(obj, label) {
  try { const c = VP.fromConfig(obj); let name = c.name; for (let i = 2; CONFIGS[name]; i++) name = `${c.name} (${i})`; CONFIGS[name] = c; return name; }
  catch (e) { showMsg(`${label}: ${e.message}`, true); return null; }
}
async function loadFiles(files) {
  let last = null;
  for (const f of files) { let o; try { o = JSON.parse(await f.text()); } catch (e) { showMsg(`${f.name}: not valid JSON (${e.message})`, true); continue; } last = addConfig(o, f.name) || last; }
  if (last) { setConstellation([...S.sel, last]); showMsg(`loaded '${last}' and added it to the selection`); }
}
$("cfgfile").onchange = (e) => { loadFiles([...e.target.files]); e.target.value = ""; };
addEventListener("dragover", (e) => e.preventDefault());
addEventListener("drop", (e) => { e.preventDefault(); loadFiles([...e.dataTransfer.files].filter((f) => /\.json$/i.test(f.name))); });
$("preset").innerHTML = Object.keys(PRESETS).map((k) => `<option>${k}</option>`).join("");
$("preset").onchange = (e) => { const p = PRESETS[e.target.value]; if (p) setLocation(...p); };
$("lat").onchange = $("lon").onchange = () => setLocation(+$("lat").value, +$("lon").value);
$("mask").onchange = (e) => { S.mask = +e.target.value; dayDirty = true; drawMap.cache = null; };
for (const [id, k] of [["optOrbits", "orbits"], ["optLinks", "links"], ["optHeat", "heat"]]) $(id).onchange = (e) => (S.opts[k] = e.target.checked);
$("time").oninput = (e) => (S.t = +e.target.value);
$("speed").onchange = (e) => (S.speed = +e.target.value);
const togglePlay = () => { S.playing = !S.playing; $("play").textContent = S.playing ? "⏸" : "▶"; };
$("play").onclick = togglePlay;
addEventListener("keydown", (e) => { if (e.code === "Space" && !/INPUT|SELECT/.test(e.target.tagName)) { e.preventDefault(); togglePlay(); } });

mapC.addEventListener("click", (e) => {
  const r = mapC.getBoundingClientRect(); setLocation(90 - (e.clientY - r.top) / r.height * 180, (e.clientX - r.left) / r.width * 360 - 180);
});
let down = null; const ray = new THREE.Raycaster();
renderer.domElement.addEventListener("pointerdown", (e) => (down = [e.clientX, e.clientY]));
renderer.domElement.addEventListener("pointerup", (e) => {
  if (!down || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return;
  const r = renderer.domElement.getBoundingClientRect();
  ray.setFromCamera(new THREE.Vector2(((e.clientX - r.left) / r.width) * 2 - 1, -((e.clientY - r.top) / r.height) * 2 + 1), camera);
  const hit = ray.intersectObject(earth)[0]; if (!hit) return;
  const p = earth.worldToLocal(hit.point.clone()), xe = p.x, ye = -p.z, ze = p.y;     // three-local -> ECEF
  setLocation(Math.asin(ze / Math.hypot(xe, ye, ze)) * R2D, Math.atan2(ye, xe) * R2D);
});

// ------------------------------------------------------------------ main loop
const params = new URLSearchParams(location.search);
Object.assign(CONFIGS, VP.CONSTELLATIONS);      // built-ins (native definitions in core.js); user JSON files are added on top
for (const o of window.VP_CURRENT || []) {         // real in-orbit state from the TLE snapshot (data generated by python/scripts/import_tle.py)
  try { const c = VP.fromConfig(o); c.group = VP.SYSTEM_GROUP[o.system]; c.system = o.system; c.state = `current (${c.shells.reduce((n, x) => n + x.custom.length, 0)})`; CONFIGS[c.name] = c; } catch (e) { showMsg("current-state data: " + e.message, true); }
}
if (params.get("config")) { try { addConfig(await (await fetch(params.get("config"))).json(), params.get("config")); } catch (e) { showMsg("config URL: " + e.message, true); } }
setConstellation(params.get("c") ? params.get("c").split("|") : params.get("config") ? [Object.keys(CONFIGS).pop()] : [Object.keys(CONFIGS)[0]]);
setLocation(+(params.get("lat") ?? 13.03), +(params.get("lon") ?? 77.57));
if (params.get("mask")) { S.mask = +params.get("mask"); $("mask").value = params.get("mask"); }
S.t = +(params.get("t") ?? 0); if (params.get("play") === "1") togglePlay();
resize();
{ const u = userECEF(), d = ecefToEci(u, WE * S.t), n = Math.hypot(...d); camera.position.set(...e2t(d[0] / n * 22000, d[1] / n * 22000, d[2] / n * 22000 + 9000)); camera.lookAt(0, 0, 0); }
fitted = 0; fitCamera();

let last = performance.now(), lastUi = 0;
function frame(now) {
  const dt = (now - last) / 1000; last = now;
  if (S.playing) S.t = (S.t + dt * S.speed) % 86400;
  $("time").value = S.t;
  const h = Math.floor(S.t / 3600), m = Math.floor(S.t % 3600 / 60), s = Math.floor(S.t % 60);
  $("clock").textContent = [h, m, s].map((x) => String(x).padStart(2, "0")).join(":");
  const { view, ecef } = updateScene();
  if (now - lastUi > 90) {
    lastUi = now; drawSky(view); drawMap(view, ecef); drawTelemetry(view); drawDay();
    $("hud").textContent = `${S.cname}\n${S.el.N} satellites shown · user ${S.lat.toFixed(2)}°, ${S.lon.toFixed(2)}° · mask ${S.mask}°`;
  }
  controls.update(); renderer.render(scene, camera);
  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
setInterval(() => { if (dayDirty) { dayDirty = false; computeDay(); } }, 250);
