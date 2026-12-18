#!/usr/bin/env python3
"""One-file demo: (1) run the test-suite, (2) print the headline metrics, (3) optionally launch the interactive explorer.

    python run_demo.py              tests + quick metrics (~1 min)
    python run_demo.py --gui        ... then open the interactive explorer
    python run_demo.py --full       full-resolution metrics (24 h / 3 min epochs, ~3 min)
    python run_demo.py --compare    also run the TRISHELL vs Vyomic-244 vs Xona-258 comparison (with inclination sweep)
"""
import argparse
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gui", action="store_true"); ap.add_argument("--full", action="store_true"); ap.add_argument("--compare", action="store_true")
    ap.add_argument("--skip-tests", action="store_true")
    a = ap.parse_args()
    ok = True
    if not a.skip_tests:
        print("=" * 22, "TRISHELL : tests", "=" * 22)
        suite = unittest.defaultTestLoader.discover(str(ROOT / "tests")); ok = unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful()
    print("\n" + "=" * 22, "TRISHELL : headline metrics", "=" * 22)
    import numpy as np
    from vpnt import defs
    from vpnt.core import build, equal_area_grid, evaluate, india_grid, wquantile, zone_mask
    lat, lon, w = equal_area_grid(6.0 if a.full else 10.0, 48 if a.full else 36); ila, ilo = india_grid(3.0)
    LA, LO = np.r_[lat, ila], np.r_[lon, ilo]; W = np.r_[w, np.zeros(len(ila))]; t = np.arange(0, 24 * 3600, 180. if a.full else 600.)
    archs = {"TRISHELL (222)": defs.proposed(), "Vyomic 244 (38/65 deg)": defs.vyomic_244(), "Xona 258 (assumed split)": defs.xona()}
    print(f"{'constellation':32s} mask | core: mean  min  %>=4  PDOP95  avail% | India: mean min %>=4 | maxDop[kHz] rate[Hz/s]")
    for name, sh in archs.items():
        el = build(sh)
        for mask in (10, 15):
            r = evaluate(el, LA, LO, t, float(mask)); av = ((r["nvis"] >= 4) & (r["pdop"] <= 6)).astype(float)
            c = zone_mask(LA, LO, "core") & (W > 0); i = (np.arange(len(LA)) >= len(lat))
            wt = np.repeat(W[c][:, None], len(t), 1).ravel(); n = r["nvis"][c].astype(float).ravel(); ni = r["nvis"][i].astype(float).ravel()
            print(f"{name:32s} {mask:3d}  | {(n*wt).sum()/wt.sum():9.2f} {int(n.min()):4d} {100*(wt*(n>=4)).sum()/wt.sum():6.2f} "
                  f"{wquantile(r['pdop'][c].ravel(), wt, .95):7.2f} {100*(av[c].ravel()*wt).sum()/wt.sum():7.1f} | {ni.mean():8.2f} {int(ni.min()):3d} {100*(ni>=4).mean():5.1f} | "
                  f"{np.nanmax(r['maxdop'][c])/1e3:8.1f} {np.nanmax(r['maxdopdot'][c]):10.0f}")
    if not a.full:
        print("(quick mode: coarse grid / 10-min epochs. Use --full for the report-grade numbers.)")
    if a.compare:
        subprocess.run([sys.executable, str(ROOT / "scripts" / "compare_architectures.py")], check=False)
    if a.gui:
        from vpnt.explorer import run
        run()
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
