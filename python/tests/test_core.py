"""Validation of the engine against closed-form results, model sanity checks and stored reference results.
Run:  python -m unittest discover -s tests -v      (no third-party test runner required)
"""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from vpnt import defs, deorbit, isl  # noqa: E402
from vpnt.core import (C, MU, RE, Shell, WE, build, equal_area_grid, evaluate, propagate, sso_inclination_deg,  # noqa: E402
                       user_frame, zone_mask, wquantile)


def cap_fraction(h, mask):
    r = RE + h; m = np.radians(mask)
    lam = np.pi / 2 - m - np.arcsin(RE / r * np.cos(m))
    return (1 - np.cos(lam)) / 2


def scan_min_separation(shells, days=0.25, dt=2.0, chunk=150):
    el = build(shells); N = len(el["a"]); iu, ju = np.triu_indices(N, 1); dmin = np.full(len(iu), np.inf)
    n = int(days * 86400 / dt)
    for k0 in range(0, n, chunk):
        t = np.arange(k0, min(k0 + chunk, n) + 1) * dt
        pos, _ = propagate(el, t); R = pos[ju] - pos[iu]; A, B = R[:, :, :-1], R[:, :, 1:]; D = B - A
        tau = np.clip(-(A * D).sum(1) / ((D ** 2).sum(1) + 1e-12), 0, 1)
        dmin = np.minimum(dmin, np.sqrt(((A + tau[:, None, :] * D) ** 2).sum(1)).min(1))
    same = el["shell"][iu] == el["shell"][ju]
    return dict(all=float(dmin.min()), intra=float(dmin[same].min()), inter=float(dmin[~same].min()) if (~same).any() else None,
                n_lt10=int((dmin < 10).sum()))


class ClosedForm(unittest.TestCase):
    def test_slant_range_matches_vyomic_3220km(self):
        r = RE + 1250; e = np.radians(10)
        self.assertAlmostEqual(np.sqrt(r ** 2 - (RE * np.cos(e)) ** 2) - RE * np.sin(e), 3220, delta=5)

    def test_sso_inclination(self):
        self.assertAlmostEqual(sso_inclination_deg(1250), 100.665, places=2)
        self.assertAlmostEqual(sso_inclination_deg(1000), 99.48, places=1)

    def test_orbit_radius_constant(self):
        el = build([Shell("t", 10, 10, 1250, 70, 1)]); pos, _ = propagate(el, np.arange(0, 6000, 300.))
        self.assertTrue(np.allclose(np.linalg.norm(pos, axis=1), RE + 1250))

    def test_zenith_satellite(self):
        el = build([Shell("t", 1, 1, 1250, 0.0, 0)]); el["u0"][:] = 0; el["raan0"][:] = 0
        r = evaluate(el, np.array([0.]), np.array([0.]), np.array([0.]), 89.9, dop=False)
        self.assertEqual(r["nvis"][0, 0], 1); self.assertAlmostEqual(r["minrng"][0, 0], 1250, places=6)

    def test_dop_canonical_geometry(self):
        E = np.radians(30)
        los = [(0, 0, 1)] + [(np.cos(E) * np.sin(a), np.cos(E) * np.cos(a), np.sin(E)) for a in np.radians([0, 120, 240])]
        H = np.array([[-l[0], -l[1], -l[2], 1] for l in los]); Q = np.linalg.inv(H.T @ H)
        self.assertAlmostEqual(np.sqrt(Q[0, 0] + Q[1, 1] + Q[2, 2]), 2.667, places=2)

    def test_ergodic_mean_nvis_equals_n_times_cap_fraction(self):
        lat, lon, w = equal_area_grid(10, 36); el = build([Shell("w", 12, 14, 1250, 70, 3)]); t = np.arange(0, 48 * 3600, 400.)
        for mask in (10, 15):
            r = evaluate(el, lat, lon, t, mask, dop=False, doppler=False)
            self.assertAlmostEqual((r["nvis"].mean(1) * w).sum() / (168 * cap_fraction(1250, mask)), 1.0, delta=0.02)

    def test_j2_sso_raan_rate(self):
        el = build([Shell("s", 1, 1, 1250, None)]); self.assertAlmostEqual(np.degrees(el["raan_dot"][0]) * 86400, 0.98565, places=3)

    def test_geo_like_satellite_stationary_in_ecef(self):
        a = (MU / WE ** 2) ** (1 / 3); el = build([Shell("g", 1, 1, a - RE, 0.0, 0)]); el["raan_dot"][:] = 0; el["u_dot"][:] = WE
        p, v = propagate(el, np.array([0., 3600.])); self.assertLess(np.linalg.norm(v[0, :, 0]), 1e-6)

    def test_weighted_quantile(self):
        self.assertAlmostEqual(wquantile(np.arange(101.), np.ones(101), 0.5), 50.0, delta=0.6)


class Models(unittest.TestCase):
    def test_450x1250_decay_is_decades_not_5yr(self):
        self.assertTrue(15 < deorbit.lifetime_years(450, 1250, 50) < 35)

    def test_dv_5yr_disposal_at_1250(self):
        p5 = deorbit.perigee_for_lifetime(1250, 5, 50); self.assertAlmostEqual(deorbit.dv_perigee_lower(1250, p5), 230, delta=10)

    def test_proposed_design_is_collision_safe(self):
        s = scan_min_separation(defs.proposed()); self.assertEqual(s["n_lt10"], 0); self.assertGreater(s["intra"], 100)
        self.assertGreaterEqual(s["inter"], 29.9)

    def test_bad_walker_phasing_is_detected(self):
        self.assertLess(scan_min_separation([Shell("LOW", 4, 10, 1370, 25, 2)])["all"], 1.0)

    def test_isl_3fixed_plus_1_reaches_all(self):
        sh = defs.proposed(); el = build(sh); r = isl.analyse(el, sh, np.array([0., 1800., 3600.]), "3fixed+1", rmax=6500.)
        self.assertTrue(all(x["reach"] == 1.0 for x in r))
        r2 = isl.analyse(el, sh, np.array([0.]), "2fixed", rmax=6500.); self.assertLess(r2[0]["reach"], 0.5)

    def test_proposed_is_250_with_spares(self):
        self.assertEqual(sum(s.T for s in defs.proposed()) + 28, 250)
        self.assertEqual(sum(s.T for s in defs.vyomic_244()), 244)


class ReferenceResults(unittest.TestCase):
    """Re-simulate TRISHELL at 15 deg and compare to the stored reference JSON (also used to validate the MATLAB port)."""
    def test_proposed_matches_stored_reference(self):
        ref = json.load(open(ROOT / "results" / "eval_proposed_15.json"))
        lat, lon, w = equal_area_grid(6.0, 48); el = build(defs.proposed()); t = np.arange(0, 24 * 3600, 180.)
        r = evaluate(el, lat, lon, t, 15.0)
        core = zone_mask(lat, lon, "core"); X = r["nvis"][core]; ww = np.repeat(w[core][:, None], X.shape[1], 1)
        self.assertAlmostEqual(float((X * ww).sum() / ww.sum()), ref["zones"]["core"]["nvis"]["mean"], places=2)
        self.assertEqual(int(X.min()), ref["zones"]["core"]["nvis"]["min"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
