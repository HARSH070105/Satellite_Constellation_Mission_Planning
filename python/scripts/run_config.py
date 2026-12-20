"""Evaluate any constellation config file(s) and print / save coverage metrics.

    python scripts/run_config.py my.json | gps | galileo | gps+galileo+beidou ... [--combine] [--masks 10 15] [--quick]

Zones: core 20S-55N, ext 70S-70N, global, india. Availability = N>=4 & PDOP<=6. 24 h, 3 min step (--quick: 6 min, coarser grid).
Writes results/config_<name>.csv (one row per mask x zone).
"""
import argparse, csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from vpnt import config, defs
from vpnt.core import build, equal_area_grid, evaluate, india_grid, wquantile, zone_mask

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("files", nargs="+"); ap.add_argument("--masks", type=float, nargs="+", default=[10, 15]); ap.add_argument("--quick", action="store_true")
ap.add_argument("--combine", action="store_true", help="evaluate all listed constellations together as ONE (same as joining with +)")
a = ap.parse_args()
lat, lon, w = equal_area_grid(8.0 if a.quick else 6.0, 36 if a.quick else 48); ila, ilo = india_grid(3.0)
LA, LO = np.r_[lat, ila], np.r_[lon, ilo]; W = np.r_[w, np.zeros(len(ila))]
t = np.arange(0, 24 * 3600, 360. if a.quick else 180.)
hdr = ["mask_deg", "zone", "nvis_mean", "nvis_min", "pct_time_ge4", "pdop_p95", "availability_pct", "max_doppler_kHz"]
specs = ['+'.join(a.files)] if a.combine else a.files
for f in specs:
    name, shells = config.resolve_spec(f)      # built-in name (gps navic galileo glonass beidou proposed xona vyomic_244 ...), .json file, or a+b+c
    el = build(shells)
    print(f"\n== {name}: {len(el['a'])} satellites, {len(shells)} shell(s) ==\n{'mask':>5} {'zone':7s}{'Nvis mean':>10}{'min':>5}{'%>=4':>8}{'PDOP95':>8}{'avail%':>8}{'maxDop kHz':>12}")
    rows = []
    for mask in a.masks:
        r = evaluate(el, LA, LO, t, mask); av = ((r["nvis"] >= 4) & (r["pdop"] <= 6)).astype(float)
        for z in ("core", "ext", "global", "india"):
            ww = W if z != "india" else (np.arange(len(LA)) >= len(lat)).astype(float); mm = zone_mask(LA, LO, z) & (ww > 0)
            wt = np.repeat(ww[mm][:, None], len(t), 1).ravel(); g = lambda X: X[mm].astype(float).ravel()
            n = g(r["nvis"]); p = g(r["pdop"]); pd95 = wquantile(p, wt, .95) if np.isfinite(p).any() else float("nan")
            row = [mask, z, (n * wt).sum() / wt.sum(), int(n.min()), 100 * (wt * (n >= 4)).sum() / wt.sum(), pd95, 100 * (g(av) * wt).sum() / wt.sum(), np.nanmax(g(r["maxdop"])) / 1e3]
            rows.append(row); print(f"{mask:5g} {z:7s}{row[2]:10.2f}{row[3]:5d}{row[4]:8.2f}{row[5]:8.2f}{row[6]:8.1f}{row[7]:12.1f}")
    out = Path(__file__).resolve().parents[1] / "results" / f"config_{Path(f).stem if not a.combine else 'combined'}.csv"
    with open(out, "w", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(hdr); wr.writerows([[round(x, 3) if isinstance(x, float) else x for x in r] for r in rows])
    print("->", out)
