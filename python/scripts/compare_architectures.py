"""Head-to-head: TRISHELL (222 + 28 spares) vs Vyomic 244 (10x10 + 12x12 @1250 km) vs Xona 258.

Vyomic's inclinations are unknown -> sweep (incA, incB) and report the best case. Writes results/architecture_comparison.json
and prints tables.   python scripts/compare_architectures.py [--quick]
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / "results"; RES.mkdir(exist_ok=True)
import numpy as np  # noqa: E402
from vpnt import defs  # noqa: E402
from vpnt.core import build, equal_area_grid, evaluate, india_grid, wquantile, zone_mask  # noqa: E402

quick = "--quick" in sys.argv
lat, lon, w = equal_area_grid(6.0, 48); ila, ilo = india_grid(3.0)
LA, LO = np.r_[lat, ila], np.r_[lon, ilo]; W = np.r_[w, np.zeros(len(ila))]
t = np.arange(0, 24 * 3600, 180.)


def stats(shells, mask, zones=("core", "ext", "global", "india")):
    r = evaluate(build(shells), LA, LO, t, mask); av = ((r["nvis"] >= 4) & (r["pdop"] <= 6)).astype(float); out = {}
    for z in zones:
        m = zone_mask(LA, LO, z); ww = W.copy() if z != "india" else (np.arange(len(LA)) >= len(lat)).astype(float); mm = m & (ww > 0)
        wt = np.repeat(ww[mm][:, None], len(t), 1).ravel()
        f = lambda X: X[mm].astype(float).ravel()
        n = f(r["nvis"]); p = f(r["pdop"])
        out[z] = dict(nvis_mean=float((n * wt).sum() / wt.sum()), nvis_min=int(n.min()), pct_ge4=float(100 * (wt * (n >= 4)).sum() / wt.sum()),
                      pdop_p95=wquantile(p, wt, 0.95), avail=float(100 * (f(av) * wt).sum() / wt.sum()),
                      max_doppler_khz=float(np.nanmax(f(r["maxdop"])) / 1e3), max_dopdot=float(np.nanmax(f(r["maxdopdot"]))))
    return out


incs = (38, 65, 87) if quick else (38, 55, 65, 87)   # 38 (10x10) / 65 (12x12) are the Vyomic values given by the user; rest = sensitivity
print("Vyomic 244 inclination sweep (core availability %: @10 / @15)")
sweep = []
for ia in incs:
    for ib in incs:
        s10 = stats(defs.vyomic_244(ia, ib), 10, ("core",))["core"]; s15 = stats(defs.vyomic_244(ia, ib), 15, ("core",))["core"]
        sweep.append(dict(incA=ia, incB=ib, avail10=s10["avail"], avail15=s15["avail"], mean15=s15["nvis_mean"], min15=s15["nvis_min"]))
        print(f"  incA {ia:3d} incB {ib:3d}: {s10['avail']:6.1f} / {s15['avail']:6.1f}  (mean Nvis@15 {s15['nvis_mean']:.2f}, min {s15['nvis_min']})", flush=True)
best = next(d for d in sweep if d["incA"] == 38 and d["incB"] == 65)   # GIVEN pair
print("Vyomic pair (given):", best, "| best of sweep:", max(sweep, key=lambda d: (d["avail15"], d["avail10"])))
archs = {"TRISHELL (222+28 spares)": defs.proposed(), f"Vyomic 244 (inc {best['incA']}/{best['incB']})": defs.vyomic_244(best["incA"], best["incB"]), "Xona 258": defs.xona()}
res = {}
print(f"\n{'architecture':30s} mask zone   Nvis mean min  %>=4  PDOP95 avail%  maxDop[kHz] rate[Hz/s]")
for name, sh in archs.items():
    for mask in (10, 12.5, 15):
        res[f"{name}@{mask}"] = s = stats(sh, mask)
        for z, v in s.items():
            print(f"{name:30s} {mask:4} {z:6s} {v['nvis_mean']:8.2f} {v['nvis_min']:3d} {v['pct_ge4']:6.2f} {v['pdop_p95']:7.2f} {v['avail']:6.1f} {v['max_doppler_khz']:9.1f} {v['max_dopdot']:9.0f}")
json.dump(dict(sweep=sweep, best=best, results=res), open(RES / "architecture_comparison.json", "w"), indent=1)
