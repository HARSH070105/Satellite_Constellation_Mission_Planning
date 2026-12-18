from pathlib import Path
"""Spare/failure analysis: (1) coverage vs number of simultaneous failures, (2) queueing Monte-Carlo of outstanding failures,
(3) in-plane phasing dv for spare replacement."""
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
from vpnt.core import *
from vpnt import defs
from vpnt.search import grid
rng = np.random.default_rng(42)
shells = defs.proposed(); el = build(shells); N = len(el["a"])
g = grid(); t = np.arange(0, 12*3600, 300.)
core = zone_mask(g["lat"], g["lon"], "core") & (g["w"] > 0)
def cov(active, mask):
    r = evaluate(el, g["lat"], g["lon"], t, mask, dop=False, doppler=False, active=active)
    X = r["nvis"][core]; ww = np.repeat(g["w"][core][:, None], X.shape[1], 1)
    ind = zone_mask(g["lat"], g["lon"], "india"); Xi = r["nvis"][ind]
    return dict(min=int(X.min()), pct4=float(100*(ww*(X >= 4)).sum()/ww.sum()), mean=float((X*ww).sum()/ww.sum()),
                loc_worst=float(100*(X >= 4).mean(1).min()), india_pct4=float(100*(Xi >= 4).mean()))
out = {"degradation": []}
for k in (0, 3, 6, 10, 15, 22, 30):
    rows = []
    for rep in range(6 if k else 1):
        act = np.ones(N, bool); act[rng.choice(N, k, replace=False)] = False
        rows.append({m: cov(act, m) for m in (10, 15)})
    agg = {str(m): dict(min_worst=min(r[m]["min"] for r in rows), pct4_mean=float(np.mean([r[m]["pct4"] for r in rows])),
                        pct4_worst=min(r[m]["pct4"] for r in rows), mean=float(np.mean([r[m]["mean"] for r in rows])),
                        india_worst=min(r[m]["india_pct4"] for r in rows)) for m in (10, 15)}
    out["degradation"].append(dict(k=k, **agg)); print(k, agg, flush=True)
# --- queue Monte Carlo: failures ~ Poisson(lam*N) per year; replace by on-orbit spare (delay d1) while spares remain, else ground launch (delay d2)
def mc(lam, n_inorbit, d1=45., d2=180., years=10, launch_every=365., reps=3000):
    """Outstanding-failure statistics. Failures: Poisson(lam*N per yr). Replacement: in-plane on-orbit spare (d1 days) while
    spares remain, else wait for next replenishment launch (>= d2 days). Annual launch restores spares to n_inorbit."""
    worst, frac_gt = [], []
    for _ in range(reps):
        nf = rng.poisson(lam*N*years)
        tf = np.sort(rng.uniform(0, years*365., nf))
        spares, last_l, pending, peak = n_inorbit, 0, [], 0
        grid_days = np.arange(0, years*365., 1.0); cnt = np.zeros(len(grid_days))
        for x in tf:
            if int(x // launch_every) > last_l:
                last_l = int(x // launch_every); spares = n_inorbit
            if spares > 0:
                spares -= 1; end = x + d1
            else:
                end = max((np.floor(x/launch_every)+1)*launch_every, x + d2)
            cnt[(grid_days >= x) & (grid_days < end)] += 1
        worst.append(cnt.max()); frac_gt.append(float((cnt > 6).mean()))
    return dict(worst_p50=float(np.percentile(worst, 50)), worst_p95=float(np.percentile(worst, 95)), worst_p99=float(np.percentile(worst, 99)),
                frac_time_gt6_outstanding=float(np.mean(frac_gt)))
out["queue"] = {}
for lam in (0.02, 0.04, 0.08):
    for n_sp in (0, 15, 28):
        r = mc(lam, n_sp, reps=1500); out["queue"][f"lam{lam}_spares{n_sp}"] = r; print("lam", lam, "spares", n_sp, r, flush=True)
# --- phasing dv for slot recovery: shift by dphi within T days using small SMA offset (2 burns)
rows = []
for sh in shells:
    a = RE + sh.h; n = np.sqrt(MU/a**3); slot = 360./sh.S
    for dphi_frac, days in ((1.0, 30), (1.0, 60), (0.5, 30), (0.5, 15)):
        dphi = np.radians(slot*dphi_frac)
        da = dphi/(1.5*n*days*86400/a)           # |da| for drift over `days`
        dv = n*da*1e3                            # total two-burn dv  [m/s]  (each burn n*da/2)
        rows.append(dict(shell=sh.name, slot_deg=slot, shift_deg=slot*dphi_frac, days=days, da_km=float(da), dv_ms=float(dv)))
out["phasing"] = rows
for r in rows: print(r)
json.dump(out, open(RES/"spares.json", "w"), indent=1)
