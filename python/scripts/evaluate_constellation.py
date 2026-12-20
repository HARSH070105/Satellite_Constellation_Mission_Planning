from pathlib import Path
import sys, json, pickle, time; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
from vpnt.core import *
from vpnt import defs
name, mask = sys.argv[1], float(sys.argv[2])
inc = float(sys.argv[3]) if len(sys.argv) > 3 else None
shells = defs.from_name(name, inc)
el = build(shells)
lat, lon, w = equal_area_grid(6.0, 48)
ila, ilo = india_grid(3.0)
LA, LO = np.r_[lat, ila], np.r_[lon, ilo]; W = np.r_[w, np.zeros(len(ila))]
t = np.arange(0, 24*3600, 180.)
t0 = time.time()
r = evaluate(el, LA, LO, t, mask)
r["avail"] = ((r["nvis"] >= 4) & (r["pdop"] <= 6.0)).astype(float)
out = dict(name=name, inc=inc, mask=mask, N=int(len(el["a"])), planes=int(el["plane"].max()+1), zones={})
keys = ["nvis", "pdop", "hdop", "vdop", "tdop", "gdop", "maxdop", "maxdopdot", "avail"]
for z in ("core", "ext", "india", "global", "polar"):
    m = zone_mask(LA, LO, z)
    ww = W.copy() if z != "india" else (np.ones(len(LA))*(np.arange(len(LA)) >= len(lat)))
    sub = {}
    for k in keys:
        X = r[k].astype(float)
        mm = m & (ww > 0)
        x = X[mm]; wt = np.repeat(ww[mm][:, None], x.shape[1], 1)
        xf, wf = x.ravel(), wt.ravel()
        s = dict(mean=float(np.nansum(xf*wf)/wf[~np.isnan(xf)].sum()), min=float(np.nanmin(xf)), max=float(np.nanmax(xf)),
                 p5=wquantile(xf, wf, .05), p95=wquantile(xf, wf, .95))
        if k == "nvis":
            s["pct_ge4"] = float(100*(wf*(xf >= 4)).sum()/wf.sum()); s["worst_loc_pct_ge4"] = float(100*(x >= 4).mean(1).min())
            s["pct_ge6"] = float(100*(wf*(xf >= 6)).sum()/wf.sum())
        if k == "avail":
            s["pct"] = float(100*s["mean"]); s["worst_loc_pct"] = float(100*x.mean(1).min())
        sub[k] = s
    out["zones"][z] = sub
# latitude profile (all lon, all time)
bins = np.arange(-90, 91, 10); prof = []
for a, b in zip(bins[:-1], bins[1:]):
    m = (lat >= a) & (lat < b)
    if not m.any(): continue
    n = r["nvis"][:len(lat)][m]; p = r["pdop"][:len(lat)][m]
    prof.append(dict(lat=float((a+b)/2), nmean=float(n.mean()), nmin=int(n.min()), np5=float(np.percentile(n, 5)),
                     pdop_p95=float(np.nanpercentile(p, 95)), pdop_mean=float(np.nanmean(p)), avail=float(100*r["avail"][:len(lat)][m].mean())))
out["lat_profile"] = prof
# longitude profile (core band)
core = zone_mask(lat, lon, "core")
lb = np.arange(-180, 181, 30); lp = []
for a, b in zip(lb[:-1], lb[1:]):
    m = core & (lon >= a) & (lon < b)
    n = r["nvis"][:len(lat)][m]; lp.append(dict(lon=float((a+b)/2), nmean=float(n.mean()), nmin=int(n.min()), np5=float(np.percentile(n, 5))))
out["lon_profile"] = lp
# time profile (global, core min/mean per epoch, hourly)
tp = []
for h in range(24):
    sl = slice(h*20, (h+1)*20)
    n = r["nvis"][:len(lat), sl]; tp.append(dict(hour=h, nmean=float(n.mean()), nmin=int(n.min())))
out["time_profile"] = tp
out["runtime_s"] = time.time()-t0
tag = f"{Path(name).stem.replace(':','_')}{'' if inc is None else int(inc)}_{int(mask)}"
json.dump(out, open(RES/f"eval_{tag}.json", "w"), indent=1)
np.savez_compressed(RES/f"maps_{tag}.npz", lat=LA, lon=LO, w=W, nvis_mean=r["nvis"].mean(1), nvis_min=r["nvis"].min(1),
                    pdop_p95=np.nanpercentile(r["pdop"], 95, axis=1), maxdop_max=np.nanmax(r["maxdop"], axis=1))
print(tag, "done", round(out["runtime_s"]), "s")
