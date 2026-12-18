"""Core astrodynamics + coverage engine (numpy only).

Conventions: km, s, rad internally; degrees at the API edge.
Frames: ECI (epoch GMST=0) -> ECEF by Earth rotation angle we*t.
J2: first-order secular rates (RAAN, arg-lat) for circular orbits.
"""
from dataclasses import dataclass, field
import numpy as np

RE = 6378.137
MU = 398600.4418
J2 = 1.08262668e-3
WE = 7.2921150e-5
C = 299792.458
SOLAR_DAY = 86400.0
SUN_RATE = 2 * np.pi / (365.2422 * SOLAR_DAY)   # mean sun RA rate [rad/s]
L1 = 1.57542e9


def sso_inclination_deg(h_km):
    """Sun-synchronous inclination for circular orbit at altitude h (J2 secular)."""
    a = RE + h_km
    n = np.sqrt(MU / a**3)
    cosi = -SUN_RATE / (1.5 * J2 * (RE / a) ** 2 * n)
    return float(np.degrees(np.arccos(cosi)))


@dataclass
class Shell:
    name: str
    P: int                 # planes
    S: int                 # sats per plane
    h: float               # altitude km
    inc: float             # deg (None -> SSO)
    F: int = 1             # Walker phasing
    raan_span: float = 360.0   # 360 = Walker delta, 180 = Walker star
    raan_off: float = 0.0  # deg
    ltan_hours: list = None    # optional explicit per-plane LTAN (SSO)
    phase_off: float = 0.0     # deg, extra in-plane phase offset (for inter-shell safety)

    @property
    def T(self):
        return self.P * self.S

    def inc_deg(self):
        return sso_inclination_deg(self.h) if self.inc is None else self.inc


def rates(a, inc):
    n0 = np.sqrt(MU / a**3)
    f = 1.5 * J2 * (RE / a) ** 2 * n0
    raan_dot = -f * np.cos(inc)
    u_dot = n0 + 0.5 * f * (5 * np.cos(inc) ** 2 - 1) + 0.5 * f * (3 * np.cos(inc) ** 2 - 1)
    return raan_dot, u_dot


def build(shells):
    """Return dict of per-satellite element arrays for a list of Shells."""
    cols = {k: [] for k in ("a", "inc", "raan0", "u0", "shell", "plane", "slot", "raan_dot", "u_dot")}
    gplane = 0
    for si, sh in enumerate(shells):
        a = RE + sh.h
        inc = np.radians(sh.inc_deg())
        rd, ud = rates(a, inc)
        for p in range(sh.P):
            if sh.ltan_hours is not None:
                raan = np.radians((sh.ltan_hours[p] - 12.0) * 15.0)
            else:
                raan = np.radians(sh.raan_off) + np.radians(sh.raan_span) * p / sh.P
            for s in range(sh.S):
                u = 2 * np.pi * s / sh.S + 2 * np.pi * sh.F * p / sh.T + np.radians(sh.phase_off)
                for k, v in zip(cols, (a, inc, raan, u % (2 * np.pi), si, gplane, s, rd, ud)):
                    cols[k].append(v)
            gplane += 1
    return {k: np.asarray(v) for k, v in cols.items()}


def propagate(el, t):
    """t: array [Nt] seconds. Returns ecef [N,3,Nt] pos km, vel [N,3,Nt] km/s (rotating-frame)."""
    t = np.atleast_1d(t)[None, :]
    a = el["a"][:, None]; inc = el["inc"][:, None]
    O = el["raan0"][:, None] + el["raan_dot"][:, None] * t
    u = el["u0"][:, None] + el["u_dot"][:, None] * t
    co, so, cu, su = np.cos(O), np.sin(O), np.cos(u), np.sin(u)
    ci, si = np.cos(inc), np.sin(inc)
    x = a * (co * cu - so * su * ci)
    y = a * (so * cu + co * su * ci)
    z = a * su * si
    vm = a * el["u_dot"][:, None]
    vx = vm * (-co * su - so * cu * ci)
    vy = vm * (-so * su + co * cu * ci)
    vz = vm * cu * si
    g = WE * t
    cg, sg = np.cos(g), np.sin(g)
    xe, ye = x * cg + y * sg, -x * sg + y * cg
    vxe = vx * cg + vy * sg + WE * ye
    vye = -vx * sg + vy * cg - WE * xe
    return np.stack([xe, ye, z], 1), np.stack([vxe, vye, vz], 1)


# ---------------------------------------------------------------- grids
def equal_area_grid(dlat=5.0, nlon_eq=72, lat_max=90.0):
    """Lat rows with lon count ~ cos(lat): ~equal-area points (fixes pole oversampling)."""
    lats, lons = [], []
    for la in np.arange(-90 + dlat / 2, 90, dlat):
        if abs(la) > lat_max:
            continue
        n = max(3, int(round(nlon_eq * np.cos(np.radians(la)))))
        lo = (np.arange(n) + 0.5) * 360.0 / n - 180.0
        lats += [la] * n; lons += list(lo)
    lat = np.array(lats); lon = np.array(lons)
    w = np.cos(np.radians(lat)) / np.array([max(3, int(round(nlon_eq * np.cos(np.radians(l))))) for l in lat])
    return lat, lon, w / w.sum()


def india_grid(step=3.0):
    la, lo = np.meshgrid(np.arange(8, 37.1, step), np.arange(68, 97.1, step))
    return la.ravel(), lo.ravel()


def user_frame(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    up = np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], 1)
    east = np.stack([-np.sin(lo), np.cos(lo), np.zeros_like(lo)], 1)
    north = np.stack([-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)], 1)
    return up, east, north


# ---------------------------------------------------------------- coverage
def evaluate(el, lat, lon, t, mask_deg=10.0, dop=True, doppler=True, active=None):
    """Per user point / epoch: Nvis, PDOP/HDOP/VDOP/GDOP/TDOP, max|Doppler| [Hz], max|Doppler rate| [Hz/s].
    active: optional bool [N] to drop failed satellites. Returns dict of [M,Nt] arrays."""
    if active is not None:
        el = {k: v[active] for k, v in el.items()}
    M, Nt = len(lat), len(t)
    up, east, north = user_frame(lat, lon)
    P_u = RE * up
    sm = np.sin(np.radians(mask_deg))
    lam = (C * 1e3) / L1                  # metres
    out = {k: np.full((M, Nt), np.nan) for k in ("pdop", "hdop", "vdop", "gdop", "tdop", "maxdop", "maxdopdot", "minrng", "maxel")}
    out["nvis"] = np.zeros((M, Nt), dtype=np.int16)
    dts = 1.0
    pos_all, vel_all = propagate(el, t)
    if doppler:
        _, vel2 = propagate(el, np.asarray(t) + dts)
    for k in range(Nt):
        S = pos_all[:, :, k]; V = vel_all[:, :, k]
        d = S[None, :, :] - P_u[:, None, :]
        rng = np.linalg.norm(d, axis=2)
        u = d / rng[:, :, None]
        U = np.einsum("mnk,mk->mn", u, up)
        vis = U >= sm
        out["nvis"][:, k] = vis.sum(1)
        anyv = vis.any(1)
        if anyv.any():
            out["minrng"][:, k] = np.where(vis, rng, np.inf).min(1)
            out["minrng"][~anyv, k] = np.nan
            out["maxel"][:, k] = np.degrees(np.arcsin(np.clip(np.where(vis, U, -1).max(1), -1, 1)))
            out["maxel"][~anyv, k] = np.nan
        if doppler:
            rr = np.einsum("mnk,nk->mn", u, V) * 1e3          # m/s
            out["maxdop"][:, k] = np.where(vis, np.abs(rr), 0).max(1) / lam
            # Doppler rate: finite-difference of range-rate for the same satellite
            S2 = pos_all[:, :, k] + (V + 0) * dts  # linear extrapolation of position in rotating frame
            d2 = S2[None] - P_u[:, None, :]
            r2 = np.linalg.norm(d2, axis=2)
            rr2 = np.einsum("mnk,nk->mn", d2 / r2[:, :, None], vel2[:, :, k]) * 1e3
            out["maxdopdot"][:, k] = np.where(vis, np.abs(rr2 - rr) / dts, 0).max(1) / lam
        if dop:
            e = np.einsum("mnk,mk->mn", u, east); n_ = np.einsum("mnk,mk->mn", u, north)
            H = np.stack([-e, -n_, -U, np.ones_like(e)], 2) * vis[:, :, None]
            HtH = np.einsum("mni,mnj->mij", H, H)
            ok = vis.sum(1) >= 4
            Q = np.full_like(HtH, np.nan)
            if ok.any():
                good = ok & (np.abs(np.linalg.det(HtH)) > 1e-9)
                Q[good] = np.linalg.inv(HtH[good])
            qd = np.diagonal(Q, axis1=1, axis2=2)
            out["hdop"][:, k] = np.sqrt(qd[:, 0] + qd[:, 1])
            out["vdop"][:, k] = np.sqrt(qd[:, 2])
            out["pdop"][:, k] = np.sqrt(qd[:, 0] + qd[:, 1] + qd[:, 2])
            out["tdop"][:, k] = np.sqrt(qd[:, 3])
            out["gdop"][:, k] = np.sqrt(qd.sum(1))
    return out


def wquantile(x, w, q):
    """Weighted quantile of 1-D x with weights w (nan dropped)."""
    m = ~np.isnan(x)
    x, w = x[m], w[m]
    if x.size == 0:
        return np.nan
    i = np.argsort(x); x, w = x[i], w[i]
    c = (np.cumsum(w) - 0.5 * w) / w.sum()
    return float(np.interp(q, c, x))


def zone_mask(lat, lon, zone):
    if zone == "core":     return (lat >= -20) & (lat <= 55)
    if zone == "ext":      return (np.abs(lat) <= 70)
    if zone == "india":    return (lat >= 6) & (lat <= 37) & (lon >= 68) & (lon <= 98)
    if zone == "global":   return np.ones_like(lat, bool)
    if zone == "polar":    return np.abs(lat) > 70
    raise KeyError(zone)


def summarize(res, lat, lon, w, zone, key="nvis"):
    """Area-weighted stats of res[key] over zone: mean/min/p5/p95/max, % time>=4 (for nvis)."""
    m = zone_mask(lat, lon, zone)
    X = res[key][m].astype(float); W = np.repeat(w[m][:, None], X.shape[1], 1)
    x, ww = X.ravel(), W.ravel()
    s = dict(mean=float(np.nansum(x * ww) / ww[~np.isnan(x)].sum()),
             min=float(np.nanmin(x)) if np.isfinite(x).any() else np.nan,
             max=float(np.nanmax(x)) if np.isfinite(x).any() else np.nan,
             p5=wquantile(x, ww, 0.05), p95=wquantile(x, ww, 0.95))
    if key == "nvis":
        s["pct_ge4"] = float(100 * (ww * (x >= 4)).sum() / ww.sum())
        # worst-point (per-location) % of time with >=4
        per_loc = (X >= 4).mean(1)
        s["worst_loc_pct_ge4"] = float(100 * per_loc.min())
    return s
