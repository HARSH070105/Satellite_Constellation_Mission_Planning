"""Disposal / deorbit delta-V and orbit lifetime (orbit-averaged drag on an elliptical orbit).

Density: piecewise-exponential table, approximate moderate-solar-activity values (Vallado-style).
Treat results as +/- factor ~2-3 (solar cycle); use `solar` multiplier for sensitivity.
"""
import numpy as np
from .core import RE, MU

_TAB = [(0, 1.225, 7.249), (100, 5.297e-7, 5.877), (150, 2.070e-9, 25.5), (200, 2.789e-10, 37.1), (250, 7.248e-11, 45.5),
        (300, 2.418e-11, 53.6), (350, 9.518e-12, 53.3), (400, 3.725e-12, 58.5), (450, 1.585e-12, 60.8), (500, 6.967e-13, 63.8),
        (600, 1.454e-13, 71.8), (700, 3.614e-14, 88.7), (800, 1.170e-14, 124.6), (900, 5.245e-15, 181.1),
        (1000, 3.019e-15, 268.0), (1250, 1.2e-15, 300.0), (1500, 5.0e-16, 350.0)]   # km, kg/m3, scale height km
_H0 = np.array([r[0] for r in _TAB]); _R0 = np.array([r[1] for r in _TAB]); _SH = np.array([r[2] for r in _TAB])

def rho(h_km, solar=1.0):
    i = np.clip(np.searchsorted(_H0, h_km, side="right") - 1, 0, len(_H0) - 1)
    return solar * _R0[i] * np.exp(-(h_km - _H0[i]) / _SH[i])

def lifetime_years(h_p, h_a, B=50.0, solar=1.0, cap=300.0):
    """Years to decay (perigee < 120 km). B = m/(Cd*A) [kg/m2]. Orbit-averaged Gauss equations, drag along velocity."""
    rp, ra = RE + h_p, RE + h_a
    a = 0.5 * (rp + ra); e = max((ra - rp) / (ra + rp), 1e-5)
    t = 0.0; tmax = cap * 3.15576e7
    E = np.linspace(0, 2 * np.pi, 96, endpoint=False)
    while t < tmax:
        if a * (1 - e) - RE < 120:
            return t / 3.15576e7
        r = a * (1 - e * np.cos(E)); h = r - RE
        v = np.sqrt(MU * (2 / r - 1 / a))
        f = 0.5 * rho(h, solar) * (v * 1e3) ** 2 / B / 1e3          # drag decel [km/s2]
        cosv = (np.cos(E) - e) / (1 - e * np.cos(E))
        wgt = 1 - e * np.cos(E)                                        # time-average weight (dM = (1-e cosE) dE)
        da = np.mean(-2 * a ** 2 * v / MU * f * wgt)                   # km/s
        de = np.mean(-2 * (e + cosv) / v * f * wgt)                    # 1/s
        dt = min(0.25 / max(abs(da), 1e-18), 2e-4 / max(abs(de), 1e-18), 30 * 86400.0)
        dt = max(dt, 600.0)
        a += da * dt; e = max(e + de * dt, 1e-5); t += dt
    return cap

def dv_perigee_lower(h, h_p):
    """Impulsive burn at apogee of circular orbit h to lower perigee to h_p [m/s]."""
    r = RE + h; rp = RE + h_p; at = 0.5 * (r + rp)
    return (np.sqrt(MU / r) - np.sqrt(MU * (2 / r - 1 / at))) * 1e3

def dv_raise(h, h_to):
    """Hohmann dv (two burns) to raise circular orbit h -> circular h_to [m/s]."""
    r1, r2 = RE + h, RE + h_to; at = 0.5 * (r1 + r2)
    d1 = np.sqrt(MU * (2 / r1 - 1 / at)) - np.sqrt(MU / r1)
    d2 = np.sqrt(MU / r2) - np.sqrt(MU * (2 / r2 - 1 / at))
    return (d1 + d2) * 1e3

def perigee_for_lifetime(h, years, B, solar=1.0):
    """Highest perigee altitude [km] (bisect) whose decay time from apogee=h is <= years."""
    lo, hi = 150.0, h - 1.0
    if lifetime_years(hi, h, B, solar, years * 3) <= years:
        return hi
    for _ in range(22):
        mid = 0.5 * (lo + hi)
        if lifetime_years(mid, h, B, solar, years * 3) <= years: lo = mid
        else: hi = mid
    return lo

def prop_mass(m0, dv, isp):
    return m0 * (1 - np.exp(-dv / (9.80665 * isp)))
