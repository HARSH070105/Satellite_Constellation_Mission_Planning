/* Core astrodynamics + coverage engine — JavaScript port of python/vpnt/core.py and defs.py.
 * km, s, rad internally.  ECI frame with GMST=0 at t=0; ECEF = Rz(-we*t) * ECI.
 * J2: first-order secular rates (RAAN, arg-latitude) for circular orbits.
 * Exposes a single global `VP` (browser) / module.exports (node).
 */
(function (root) {
  "use strict";
  const RE = 6378.137, MU = 398600.4418, J2 = 1.08262668e-3, WE = 7.2921150e-5, C = 299792.458;
  const SUN_RATE = 2 * Math.PI / (365.2422 * 86400), L1 = 1.57542e9;
  const D2R = Math.PI / 180, R2D = 180 / Math.PI;

  function ssoInclinationDeg(h) {
    const a = RE + h, n = Math.sqrt(MU / (a * a * a));
    return Math.acos(-SUN_RATE / (1.5 * J2 * (RE / a) ** 2 * n)) * R2D;
  }

  /** One explicit satellite -> [raan_deg, u_deg, ecc, argp_deg, alt_km|null, inc_deg|null]; u = argp + mean anomaly (circular: arg. of latitude). */
  function satEntry(x, where, num) {
    const raan = num(x, "raan_deg", where), ecc = x.eccentricity === undefined ? 0 : num(x, "eccentricity", where, 0, 0.5), argp = x.arg_perigee_deg === undefined ? 0 : num(x, "arg_perigee_deg", where);
    let u;
    if (x.mean_anomaly_deg !== undefined) u = argp + num(x, "mean_anomaly_deg", where);
    else if (x.arg_lat_deg !== undefined && ecc === 0 && argp === 0) u = num(x, "arg_lat_deg", where);
    else throw new Error(`${where}: give 'arg_lat_deg' (circular) or 'mean_anomaly_deg' (+ 'arg_perigee_deg', 'eccentricity')`);
    return [raan, u, ecc, argp, x.altitude_km === undefined ? null : num(x, "altitude_km", where, 150, 60000), x.inclination_deg === undefined ? null : num(x, "inclination_deg", where, 0, 180)];
  }

  /** Validate a constellation config (see web/constellations/README.md) -> {name, note, shells}. Throws Error with a readable message. */
  function fromConfig(cfg) {
    if (!cfg || !Array.isArray(cfg.shells) || !cfg.shells.length) throw new Error("config needs a non-empty 'shells' list");
    const num = (o, k, where, lo, hi, def, int) => {
      const v = o[k] === undefined ? def : o[k];
      if (v === undefined) throw new Error(`${where}: missing '${k}'`);
      if (typeof v !== "number" || !isFinite(v)) throw new Error(`${where}: '${k}' must be a number, got ${JSON.stringify(v)}`);
      if (int && !Number.isInteger(v)) throw new Error(`${where}: '${k}' must be an integer, got ${v}`);
      if ((lo !== undefined && v < lo) || (hi !== undefined && v > hi)) throw new Error(`${where}: '${k}'=${v} outside [${lo}, ${hi}]`);
      return v;
    };
    const shells = cfg.shells.map((s, i) => {
      const where = `shell #${i + 1} (${s.name || "?"})`, name = String(s.name || `shell${i + 1}`), h = num(s, "altitude_km", where, 150, 60000);
      let inc;
      if (s.inclination_deg === "sso") {
        const a = RE + h, x = SUN_RATE / (1.5 * J2 * (RE / a) ** 2 * Math.sqrt(MU / (a * a * a)));
        if (Math.abs(x) > 1) throw new Error(`${where}: no sun-synchronous inclination exists at ${h} km`);
        inc = null;
      } else inc = num(s, "inclination_deg", where, 0, 180);
      const sh = { name, h, inc, F: 1, span: 360, ltan: null, custom: null, keep: null, raanOff: 0, phaseOff: 0 };
      if (s.satellites !== undefined) {
        if (!Array.isArray(s.satellites) || !s.satellites.length) throw new Error(`${where}: 'satellites' must be a non-empty list`);
        sh.custom = s.satellites.map((x) => satEntry(x, where, num));
        sh.P = sh.custom.length; sh.S = 1; return sh;
      }
      sh.P = num(s, "planes", where, 1, 500, undefined, true); sh.S = num(s, "sats_per_plane", where, 1, 500, undefined, true);
      sh.F = num(s, "phasing", where, undefined, undefined, 1); sh.span = num(s, "raan_span_deg", where, 0, 360, 360);
      sh.raanOff = num(s, "raan_offset_deg", where, undefined, undefined, 0); sh.phaseOff = num(s, "phase_offset_deg", where, undefined, undefined, 0);
      if (s.ltan_hours !== undefined) {
        if (!Array.isArray(s.ltan_hours) || s.ltan_hours.length !== sh.P || s.ltan_hours.some((x) => typeof x !== "number")) throw new Error(`${where}: 'ltan_hours' must be a list of ${sh.P} numbers (one per plane)`);
        sh.ltan = s.ltan_hours;
      }
      if (s.plane_indices !== undefined) {
        if (!Array.isArray(s.plane_indices) || !s.plane_indices.length || s.plane_indices.some((k) => !Number.isInteger(k) || k < 0 || k >= sh.P)) throw new Error(`${where}: 'plane_indices' must be a non-empty list of integers in [0, ${sh.P - 1}]`);
        sh.keep = [...new Set(s.plane_indices)].sort((a, b) => a - b);
      }
      return sh;
    });
    const total = shells.reduce((n, x) => n + shellCount(x), 0);
    if (total > 5000) throw new Error(`${total} satellites is more than the viewer supports (5000)`);
    return { name: String(cfg.name || "unnamed"), note: String(cfg.note || ""), shells, system: cfg.system, state: cfg.state, snapshot: cfg.snapshot_utc };
  }

  // ---- built-in constellations (native definitions; user-supplied ones come from JSON via fromConfig) ----
  const sh = (name, P, S, h, inc, F = 1, span = 360, ltan = null, custom = null, keep = null) => ({ name, P, S, h, inc, F, span, ltan, custom, keep, raanOff: 0, phaseOff: 0 });
  const shellCount = (s) => (s.custom ? s.custom.length : (s.keep ? s.keep.length : s.P) * s.S);
  const GEO_H = 35786.0;
  /** n QZO-type satellites (e=0.075, perigee 270°) on ONE ground track with mean longitude centreLon, equally spaced in time (same-track rule: RAAN = W0 - d, M = M0 + d). */
  const qzo = (n, centreLon, phase0 = 0) => Array.from({ length: n }, (_, k) => { const d = 360 * k / n + phase0; return [centreLon - 270 - d, 270 + d, 0.075, 270, null, null]; });
  const BUILTIN = {
    "TRISHELL (proposed, 222)": {
      note: "3 shells: SSO 3×18 @1430 km · MID 8×16 @1400 km, 55° · LOW 4×10 @1370 km, 25°  (+28 spares not shown)",
      shells: () => [sh("SSO", 3, 18, 1430, null, 1, 180, [6, 10, 14]), sh("MID", 8, 16, 1400, 55, 3), sh("LOW", 4, 10, 1370, 25, 1)],
    },
    "TRISHELL phase 3 (168)": {
      note: "STAGED DEPLOYMENT (report): LOW ×4 planes + all 8 MID planes (no SSO yet)",
      shells: () => [sh("MID", 8, 16, 1400, 55, 3), sh("LOW", 4, 10, 1370, 25, 1)],
    },
    "TRISHELL phase 2 (104)": {
      note: "STAGED DEPLOYMENT (report): LOW ×4 + MID ×4 planes — regional PNT (India ≥4 sats 99.5 % / 88.7 % at 10° / 15°)",
      shells: () => [sh("MID", 8, 16, 1400, 55, 3, 360, null, null, [1, 3, 5, 7]), sh("LOW", 4, 10, 1370, 25, 1)],
    },
    "TRISHELL phase 1 MVP (72)": {
      note: "STAGED DEPLOYMENT (report): LOW ×4 + MID ×2 planes — India MVP (timing / hybrid positioning; India ≥4 sats 78.6 % / 50.9 % at 10° / 15°)",
      shells: () => [sh("MID", 8, 16, 1400, 55, 3, 360, null, null, [1, 3]), sh("LOW", 4, 10, 1370, 25, 1)],
    },
    "Vyomic 244": {
      note: "10×10 @38° + 12×12 @65°, 1250 km (inclinations given; phasing F=1 assumed)",
      shells: () => [sh("VYO-A", 10, 10, 1250, 38, 1), sh("VYO-B", 12, 12, 1250, 65, 1)],
    },
    "Xona 258": {
      note: "12 planes @53° + 6 planes @97°, 1080 km (sats/plane 14 and 15 are an assumption → 258)",
      shells: () => [sh("XONA-MID", 12, 14, 1080, 53, 1), sh("XONA-POL", 6, 15, 1080, 97, 1, 180)],
    },
    "GPS (24 nominal)": {
      note: "24/6/1 Walker: 6 planes × 4 sats, 55°, 20180 km (nominal slots; the real constellation has ~31 non-uniform satellites)",
      shells: () => [sh("GPS", 6, 4, 20180, 55, 1)],
    },
    "NavIC / IRNSS (7)": {
      note: "3 GEO (32.5°E, 83°E, 131.5°E) + 4 IGSO @29° (two figure-8 ground tracks crossing the equator at 55°E and 111.75°E, 2 sats each 90° apart on the track, tracks staggered 90°); nominal",
      shells: () => [sh("GEO", 1, 3, GEO_H, 0, 1, 360, null, [[0, 32.5], [0, 83], [0, 131.5]]),
                     sh("IGSO", 2, 2, GEO_H, 29, 1, 360, null, [[55, 0], [325, 90], [21.75, 90], [291.75, 180]])],
    },
    "Galileo (24 nominal)": {
      note: "24/3/1 Walker: 3 planes × 8, 56°, 23222 km (the real system plans 30 with 2 spares per plane)",
      shells: () => [sh("GAL", 3, 8, 23222, 56, 1)],
    },
    "GLONASS (24 nominal)": {
      note: "24/3/1 Walker: 3 planes × 8, 64.8°, 19130 km",
      shells: () => [sh("GLO", 3, 8, 19130, 64.8, 1)],
    },
    "BeiDou-3 (30)": {
      note: "24 MEO (24/3/1, 55°, 21528 km) + 3 GEO (80°E, 110.5°E, 140°E) + 3 IGSO @55° on one ground track crossing the equator at 118°E",
      shells: () => [sh("BDS-MEO", 3, 8, 21528, 55, 1), sh("BDS-GEO", 1, 3, GEO_H, 0, 1, 360, null, [[0, 80], [0, 110.5], [0, 140]]),
                     sh("BDS-IGSO", 3, 1, GEO_H, 55, 1, 360, null, [[118, 0], [358, 120], [238, 240]])],
    },
    "QZSS (4)": {
      note: "3 QZO (e=0.075, 41°, apogee over the north, ground-track centre 135°E) + 1 GEO (127°E). Nominal Keplerian values; the real satellites sit at ~139–148°E — see 'current'",
      shells: () => [sh("QZSS-GEO", 1, 1, GEO_H, 0, 1, 360, null, [[0, 127]]), sh("QZSS-QZO", 3, 1, GEO_H, 41, 1, 360, null, qzo(3, 135))],
    },
    "QZSS 7-sat plan": {
      note: "PLANNED (Cabinet Office; Wikipedia: 4 QZO + 2 GEO + 1 quasi-GEO). ILLUSTRATIVE layout: 4 QZO at 135°E, GEOs 127°E / 90.5°E, quasi-GEO modelled as GEO at 185°E",
      shells: () => [sh("QZSS-GEO", 1, 3, GEO_H, 0, 1, 360, null, [[0, 127], [0, 90.5], [0, 185]]), sh("QZSS-QZO", 4, 1, GEO_H, 41, 1, 360, null, qzo(4, 135))],
    },
    "QZSS 11-sat plan": {
      note: "UNDER CONSIDERATION, late 2030s: the 7 above + 2 QZO around 90°E + 2 QZO around 190°E. ILLUSTRATIVE (slot phasing assumed)",
      shells: () => [sh("QZSS-GEO", 1, 3, GEO_H, 0, 1, 360, null, [[0, 127], [0, 90.5], [0, 185]]), sh("QZSS-QZO", 4, 1, GEO_H, 41, 1, 360, null, qzo(4, 135)),
                     sh("QZSS-QZO-90E", 2, 1, GEO_H, 41, 1, 360, null, qzo(2, 90, 45)), sh("QZSS-QZO-190E", 2, 1, GEO_H, 41, 1, 360, null, qzo(2, 190, 45))],
    },
    "Iridium (66, LEO)": {
      note: "66/6/2 Walker star, 780 km, 86.4° — comms constellation with a PNT service; metrics here assume idealised GNSS-like ranging from every satellite",
      shells: () => [sh("IRIDIUM", 6, 11, 780, 86.4, 2, 180)],
    },
  };
  const META = {   // menu grouping, system + state, short labels
    "TRISHELL (proposed, 222)": ["LEO PNT designs", "TRISHELL", "proposed (222)"], "TRISHELL phase 3 (168)": ["LEO PNT designs", "TRISHELL", "phase 3 (168)"],
    "TRISHELL phase 2 (104)": ["LEO PNT designs", "TRISHELL", "phase 2 (104)"], "TRISHELL phase 1 MVP (72)": ["LEO PNT designs", "TRISHELL", "phase 1 (72)"], "Vyomic 244": ["LEO PNT designs", "Vyomic", "design (244)"], "Xona 258": ["LEO PNT designs", "Xona", "design (258)"],
    "Iridium (66, LEO)": ["LEO PNT designs", "Iridium", "in service (66)"],
    "GPS (24 nominal)": ["Global GNSS (MEO)", "GPS", "design (24)"], "Galileo (24 nominal)": ["Global GNSS (MEO)", "Galileo", "design (24)"],
    "GLONASS (24 nominal)": ["Global GNSS (MEO)", "GLONASS", "design (24)"], "BeiDou-3 (30)": ["Global GNSS (MEO)", "BeiDou", "design (30)"],
    "NavIC / IRNSS (7)": ["Regional (GEO/IGSO)", "NavIC", "design (7)"],
    "QZSS (4)": ["Regional (GEO/IGSO)", "QZSS", "design (4)"], "QZSS 7-sat plan": ["Regional (GEO/IGSO)", "QZSS", "planned (7)"], "QZSS 11-sat plan": ["Regional (GEO/IGSO)", "QZSS", "future (11)"],
  };
  const SYSTEM_GROUP = Object.fromEntries(Object.values(META).map(([g, sys]) => [sys, g]));
  const CONSTELLATIONS = Object.fromEntries(Object.entries(BUILTIN).map(([k, v]) => [k, { name: k, note: v.note, shells: v.shells(), group: META[k][0], system: META[k][1], state: META[k][2] }]));

  function rates(a, inc) {
    const n0 = Math.sqrt(MU / (a * a * a)), f = 1.5 * J2 * (RE / a) ** 2 * n0, ci2 = Math.cos(inc) ** 2;
    return [-f * Math.cos(inc), n0 + 0.5 * f * (5 * ci2 - 1) + 0.5 * f * (3 * ci2 - 1)];
  }

  /** J2 secular rates [raan_dot, argp_dot, M_dot] (rad/s); argp_dot + M_dot equals rates()[1] for e = 0. */
  function ratesFull(a, inc, e) {
    const n0 = Math.sqrt(MU / (a * a * a)), p = a * (1 - e * e), f = 1.5 * J2 * (RE / p) ** 2 * n0, c2 = Math.cos(inc) ** 2;
    return [-f * Math.cos(inc), 0.5 * f * (5 * c2 - 1), n0 + 0.5 * f * Math.sqrt(1 - e * e) * (3 * c2 - 1)];
  }

  /** Build per-satellite element arrays (struct of arrays) + plane table. */
  function build(shells) {
    const N = shells.reduce((s, x) => s + shellCount(x), 0);
    const el = { N, a: new Float64Array(N), inc: new Float64Array(N), raan0: new Float64Array(N), u0: new Float64Array(N),
                 raanDot: new Float64Array(N), uDot: new Float64Array(N), shell: new Int16Array(N), plane: new Int16Array(N),
                 ecc: new Float64Array(N), argp0: new Float64Array(N), argpDot: new Float64Array(N), anyEcc: false, shells, planes: [] };
    let k = 0, gp = 0;
    shells.forEach((s, si) => {
      const a = RE + s.h, inc = (s.inc == null ? ssoInclinationDeg(s.h) : s.inc) * D2R, [rd, ud] = rates(a, inc), T = s.P * s.S;
      for (let p = 0; p < (s.custom ? 0 : s.P); p++) {
        if (s.keep && !s.keep.includes(p)) continue;
        const raan = s.ltan ? (s.ltan[p] - 12) * 15 * D2R : (s.raanOff + s.span * p / s.P) * D2R;
        el.planes.push({ shell: si, a, inc, raan0: raan, raanDot: rd, ecc: 0, argp0: 0, argpDot: 0, first: k, S: s.S });
        for (let q = 0; q < s.S; q++, k++) {
          const u = 2 * Math.PI * q / s.S + 2 * Math.PI * s.F * p / T + s.phaseOff * D2R;
          el.a[k] = a; el.inc[k] = inc; el.raan0[k] = raan; el.u0[k] = u % (2 * Math.PI);
          el.raanDot[k] = rd; el.uDot[k] = ud; el.shell[k] = si; el.plane[k] = gp;
        }
        gp++;
      }
      for (const ent of s.custom || []) {
        const e = ent[2] || 0, w = (ent[3] || 0) * D2R, a_i = ent[4] != null ? RE + ent[4] : a, inc_i = ent[5] != null ? ent[5] * D2R : inc;
        const [rd_i, wd_i, md_i] = ratesFull(a_i, inc_i, e);
        el.planes.push({ shell: si, a: a_i, inc: inc_i, raan0: ent[0] * D2R, raanDot: rd_i, ecc: e, argp0: w, argpDot: wd_i, first: k, S: 1 });
        el.a[k] = a_i; el.inc[k] = inc_i; el.raan0[k] = ent[0] * D2R; el.u0[k] = (ent[1] * D2R) % (2 * Math.PI);
        el.raanDot[k] = rd_i; el.uDot[k] = wd_i + md_i; el.ecc[k] = e; el.argp0[k] = w; el.argpDot[k] = wd_i; if (e > 0) el.anyEcc = true;
        el.shell[k] = si; el.plane[k] = gp++; k++;
      }
    });
    return el;
  }

  /** Eccentric anomaly from mean anomaly (Newton). */
  function kepler(M, e) { let E = M + e * Math.sin(M); for (let i = 0; i < 12; i++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E)); return E; }

  /** ECI position & velocity (km, km/s) of all sats at time t [s]. Returns {x,v} Float64Array(3N). */
  function propagateECI(el, t, out) {
    const N = el.N, x = out ? out.x : new Float64Array(3 * N), v = out ? out.v : new Float64Array(3 * N), general = el.anyEcc;
    for (let i = 0; i < N; i++) {
      const O = el.raan0[i] + el.raanDot[i] * t, a = el.a[i], e = el.ecc[i];
      let u = el.u0[i] + el.uDot[i] * t, r = a, vr = 0, vt = a * el.uDot[i];
      if (general) {                                             // Keplerian ellipse with J2-secular drift of Omega, omega, M
        const w = el.argp0[i] + el.argpDot[i] * t, E = kepler(u - w, e), nu = 2 * Math.atan2(Math.sqrt(1 + e) * Math.sin(E / 2), Math.sqrt(1 - e) * Math.cos(E / 2));
        const sp = Math.sqrt(MU / (a * (1 - e * e)));
        r = a * (1 - e * Math.cos(E)); vr = sp * e * Math.sin(nu); vt = sp * (1 + e * Math.cos(nu)); u = w + nu;
      }
      const co = Math.cos(O), so = Math.sin(O), cu = Math.cos(u), su = Math.sin(u), ci = Math.cos(el.inc[i]), si = Math.sin(el.inc[i]);
      const rx = co * cu - so * su * ci, ry = so * cu + co * su * ci, rz = su * si, tx = -co * su - so * cu * ci, ty = -so * su + co * cu * ci, tz = cu * si;
      x[3 * i] = r * rx; x[3 * i + 1] = r * ry; x[3 * i + 2] = r * rz;
      v[3 * i] = vr * rx + vt * tx; v[3 * i + 1] = vr * ry + vt * ty; v[3 * i + 2] = vr * rz + vt * tz;
    }
    return { x, v };
  }

  /** ECI -> ECEF (positions) and rotating-frame velocity, as in core.propagate. */
  function toECEF(eci, t) {
    const N = eci.x.length / 3, g = WE * t, cg = Math.cos(g), sg = Math.sin(g);
    const pos = new Float64Array(3 * N), vel = new Float64Array(3 * N);
    for (let i = 0; i < N; i++) {
      const x = eci.x[3 * i], y = eci.x[3 * i + 1], z = eci.x[3 * i + 2];
      const xe = x * cg + y * sg, ye = -x * sg + y * cg;
      pos[3 * i] = xe; pos[3 * i + 1] = ye; pos[3 * i + 2] = z;
      const vx = eci.v[3 * i], vy = eci.v[3 * i + 1];
      vel[3 * i] = vx * cg + vy * sg + WE * ye; vel[3 * i + 1] = -vx * sg + vy * cg - WE * xe; vel[3 * i + 2] = eci.v[3 * i + 2];
    }
    return { pos, vel };
  }

  function userFrame(latDeg, lonDeg) {
    const la = latDeg * D2R, lo = lonDeg * D2R;
    return {
      up: [Math.cos(la) * Math.cos(lo), Math.cos(la) * Math.sin(lo), Math.sin(la)],
      east: [-Math.sin(lo), Math.cos(lo), 0],
      north: [-Math.sin(la) * Math.cos(lo), -Math.sin(la) * Math.sin(lo), Math.cos(la)],
    };
  }

  /** Invert a symmetric 4x4 (Gauss-Jordan, partial pivoting). Returns null if singular. */
  function inv4(A) {
    const n = 4, M = [];
    for (let i = 0; i < n; i++) { M.push([...A[i], ...[0, 0, 0, 0].map((_, j) => (i === j ? 1 : 0))]); }
    for (let c = 0; c < n; c++) {
      let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      if (Math.abs(M[p][c]) < 1e-12) return null;
      [M[c], M[p]] = [M[p], M[c]];
      const d = M[c][c]; for (let j = 0; j < 2 * n; j++) M[c][j] /= d;
      for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c]; if (f) for (let j = 0; j < 2 * n; j++) M[r][j] -= f * M[c][j]; }
    }
    return M.map((r) => r.slice(n));
  }

  /** Geometry seen by one user at (lat,lon) given ECEF sat state. Returns per-sat az/el/range + DOP + Doppler. */
  function userView(ecef, lat, lon, maskDeg) {
    const N = ecef.pos.length / 3, { up, east, north } = userFrame(lat, lon), sm = Math.sin(maskDeg * D2R);
    const Pu = up.map((c) => c * RE), lam = C * 1e3 / L1;
    const sats = [], H = [];
    let maxDop = 0;
    for (let i = 0; i < N; i++) {
      const dx = ecef.pos[3 * i] - Pu[0], dy = ecef.pos[3 * i + 1] - Pu[1], dz = ecef.pos[3 * i + 2] - Pu[2];
      const r = Math.hypot(dx, dy, dz), ux = dx / r, uy = dy / r, uz = dz / r;
      const U = ux * up[0] + uy * up[1] + uz * up[2];
      if (U < sm) continue;
      const e = ux * east[0] + uy * east[1], n = ux * north[0] + uy * north[1] + uz * north[2];
      const rr = (ux * ecef.vel[3 * i] + uy * ecef.vel[3 * i + 1] + uz * ecef.vel[3 * i + 2]) * 1e3;
      maxDop = Math.max(maxDop, Math.abs(rr) / lam);
      sats.push({ i, el: Math.asin(Math.min(1, U)) * R2D, az: ((Math.atan2(e, n) * R2D) + 360) % 360, range: r, rangeRate: rr });
      H.push([-e, -n, -U, 1]);
    }
    const out = { sats, nvis: sats.length, maxDopplerHz: maxDop, pdop: NaN, hdop: NaN, vdop: NaN, tdop: NaN, gdop: NaN };
    if (H.length >= 4) {
      const A = [0, 1, 2, 3].map(() => [0, 0, 0, 0]);
      for (const h of H) for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) A[a][b] += h[a] * h[b];
      const Q = inv4(A);
      if (Q) {
        out.hdop = Math.sqrt(Q[0][0] + Q[1][1]); out.vdop = Math.sqrt(Q[2][2]); out.tdop = Math.sqrt(Q[3][3]);
        out.pdop = Math.sqrt(Q[0][0] + Q[1][1] + Q[2][2]); out.gdop = Math.sqrt(Q[0][0] + Q[1][1] + Q[2][2] + Q[3][3]);
      }
    }
    return out;
  }

  /** Number of visible satellites on a lat/lon grid (for the coverage heat-map). */
  function nvisGrid(ecefPos, lats, lons, maskDeg) {
    const N = ecefPos.length / 3, sm = Math.sin(maskDeg * D2R), out = new Uint8Array(lats.length);
    for (let m = 0; m < lats.length; m++) {
      const { up } = userFrame(lats[m], lons[m]), px = up[0] * RE, py = up[1] * RE, pz = up[2] * RE;
      let c = 0;
      for (let i = 0; i < N; i++) {
        const dx = ecefPos[3 * i] - px, dy = ecefPos[3 * i + 1] - py, dz = ecefPos[3 * i + 2] - pz;
        if ((dx * up[0] + dy * up[1] + dz * up[2]) >= sm * Math.hypot(dx, dy, dz)) c++;
      }
      out[m] = c;
    }
    return out;
  }

  const api = { RE, MU, WE, D2R, R2D, CONSTELLATIONS, SYSTEM_GROUP, shellCount, fromConfig, build, propagateECI, toECEF, userFrame, userView, nvisGrid, ssoInclinationDeg };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.VP = api;
})(typeof self !== "undefined" ? self : this);
