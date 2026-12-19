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

  // Shell: {name,P,S,h,inc (null => SSO),F,span (360 delta / 180 star),ltan (array|null)}
  const sh = (name, P, S, h, inc, F = 1, span = 360, ltan = null) => ({ name, P, S, h, inc, F, span, ltan });

  const CONSTELLATIONS = {
    "TRISHELL (proposed, 222)": {
      note: "3 shells: SSO 3×18 @1430 km · MID 8×16 @1400 km, 55° · LOW 4×10 @1370 km, 25°  (+28 spares not shown)",
      shells: () => [sh("SSO", 3, 18, 1430, null, 1, 180, [6, 10, 14]), sh("MID", 8, 16, 1400, 55, 3), sh("LOW", 4, 10, 1370, 25, 1)],
    },
    "Vyomic 244": {
      note: "10×10 @38° + 12×12 @65°, 1250 km (inclinations given; phasing F=1 assumed)",
      shells: () => [sh("VYO-A", 10, 10, 1250, 38, 1), sh("VYO-B", 12, 12, 1250, 65, 1)],
    },
    "Xona 258": {
      note: "12 planes @53° + 6 planes @97°, 1080 km (sats/plane 14 and 15 are an assumption → 258)",
      shells: () => [sh("XONA-MID", 12, 14, 1080, 53, 1), sh("XONA-POL", 6, 15, 1080, 97, 1, 180)],
    },
  };

  function rates(a, inc) {
    const n0 = Math.sqrt(MU / (a * a * a)), f = 1.5 * J2 * (RE / a) ** 2 * n0, ci2 = Math.cos(inc) ** 2;
    return [-f * Math.cos(inc), n0 + 0.5 * f * (5 * ci2 - 1) + 0.5 * f * (3 * ci2 - 1)];
  }

  /** Build per-satellite element arrays (struct of arrays) + plane table. */
  function build(shells) {
    const N = shells.reduce((s, x) => s + x.P * x.S, 0);
    const el = { N, a: new Float64Array(N), inc: new Float64Array(N), raan0: new Float64Array(N), u0: new Float64Array(N),
                 raanDot: new Float64Array(N), uDot: new Float64Array(N), shell: new Int16Array(N), plane: new Int16Array(N),
                 shells, planes: [] };
    let k = 0, gp = 0;
    shells.forEach((s, si) => {
      const a = RE + s.h, inc = (s.inc == null ? ssoInclinationDeg(s.h) : s.inc) * D2R, [rd, ud] = rates(a, inc), T = s.P * s.S;
      for (let p = 0; p < s.P; p++) {
        const raan = s.ltan ? (s.ltan[p] - 12) * 15 * D2R : s.span * D2R * p / s.P;
        el.planes.push({ shell: si, a, inc, raan0: raan, raanDot: rd, first: k, S: s.S });
        for (let q = 0; q < s.S; q++, k++) {
          const u = 2 * Math.PI * q / s.S + 2 * Math.PI * s.F * p / T;
          el.a[k] = a; el.inc[k] = inc; el.raan0[k] = raan; el.u0[k] = u % (2 * Math.PI);
          el.raanDot[k] = rd; el.uDot[k] = ud; el.shell[k] = si; el.plane[k] = gp;
        }
        gp++;
      }
    });
    return el;
  }

  /** ECI position & velocity (km, km/s) of all sats at time t [s]. Returns {x,v} Float64Array(3N). */
  function propagateECI(el, t, out) {
    const N = el.N, x = out ? out.x : new Float64Array(3 * N), v = out ? out.v : new Float64Array(3 * N);
    for (let i = 0; i < N; i++) {
      const O = el.raan0[i] + el.raanDot[i] * t, u = el.u0[i] + el.uDot[i] * t, a = el.a[i];
      const co = Math.cos(O), so = Math.sin(O), cu = Math.cos(u), su = Math.sin(u), ci = Math.cos(el.inc[i]), si = Math.sin(el.inc[i]);
      x[3 * i] = a * (co * cu - so * su * ci); x[3 * i + 1] = a * (so * cu + co * su * ci); x[3 * i + 2] = a * su * si;
      const vm = a * el.uDot[i];
      v[3 * i] = vm * (-co * su - so * cu * ci); v[3 * i + 1] = vm * (-so * su + co * cu * ci); v[3 * i + 2] = vm * cu * si;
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

  const api = { RE, MU, WE, D2R, R2D, CONSTELLATIONS, build, propagateECI, toECEF, userFrame, userView, nvisGrid, ssoInclinationDeg };
  if (typeof module !== "undefined" && module.exports) module.exports = api; else root.VP = api;
})(typeof self !== "undefined" ? self : this);
