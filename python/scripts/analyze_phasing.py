from pathlib import Path
"""Greedy launch ordering: one launch = one orbital plane. Objective changes by stage (India -> core band -> global)."""
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
PERSAT = len(sys.argv) > 1 and sys.argv[1] == 'persat'
from vpnt.core import *
from vpnt import defs
from vpnt.search import grid
shells = defs.proposed(); el = build(shells); N = len(el["a"]); planes = el["plane"]; P = planes.max()+1
names = []
cnt = {}
for p in range(P):
    s = int(el["shell"][planes == p][0]); cnt[s] = cnt.get(s, 0)+1; names.append(f"{shells[s].name}-{cnt[s]}")
g = grid(); t = np.arange(0, 24*3600, 300.)
Z = {z: zone_mask(g["lat"], g["lon"], z) for z in ("india", "core", "ext", "global")}
def metrics(sel):
    act = np.isin(planes, sel); out = {}
    for m in (10, 15):
        r = evaluate(el, g["lat"], g["lon"], t, m, dop=False, doppler=False, active=act)
        for z in ("india", "core", "ext"):
            zm = Z[z] & ((g["w"] > 0) if z != "india" else True)
            X = r["nvis"][zm]
            w = np.ones(len(X)) if z == "india" else g["w"][zm]; w = w/w.sum()
            out[f"{z}{m}_fill"] = float((np.minimum(X, 4)/4).mean(1) @ w)
            out[f"{z}{m}_pct4"] = float(100*((X >= 4).mean(1) @ w))
            out[f"{z}{m}_mean"] = float(X.mean(1) @ w)
    out["sats"] = int(act.sum())
    return out
order, hist = [], []
remaining = list(range(P))
while remaining:
    stage = "india" if len(order) < 5 else ("core" if len(order) < 9 else "ext")
    best = None
    for c in remaining:
        m = metrics(order+[c]); sc = (0.5*m[f"{stage}10_fill"] + 0.5*m[f"{stage}15_fill"]) / (m["sats"] if PERSAT else 1)
        if best is None or sc > best[0]: best = (sc, c, m)
    order.append(best[1]); remaining.remove(best[1])
    hist.append(dict(step=len(order), plane=int(best[1]), name=names[best[1]], stage=stage, **best[2]))
    h = hist[-1]; print(f"{h['step']:2d} +{h['name']:8s} sats={h['sats']:3d} [{stage}] India pct>=4 @10/15: {h['india10_pct4']:5.1f}/{h['india15_pct4']:5.1f} mean {h['india10_mean']:.1f}/{h['india15_mean']:.1f} | core@10 {h['core10_pct4']:5.1f} @15 {h['core15_pct4']:5.1f} | ext@10 {h['ext10_pct4']:5.1f} @15 {h['ext15_pct4']:5.1f}", flush=True)
json.dump(hist, open(RES/("phasing_persat.json" if PERSAT else "phasing.json"), "w"), indent=1)
