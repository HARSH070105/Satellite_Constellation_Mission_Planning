from pathlib import Path
"""Seasonal robustness: SSO planes drift +0.99 deg/day vs inclined shells (-2..-4 deg/day) -> relative geometry changes."""
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
from vpnt.core import *
from vpnt import defs
from vpnt.search import grid
g = grid(); out = []
el = build(defs.proposed())
for day in (0, 30, 60, 90, 120, 180, 270, 365):
    t = day*86400. + np.arange(0, 12*3600, 300.)
    for m in (10, 15):
        r = evaluate(el, g["lat"], g["lon"], t, m, dop=False, doppler=False)
        core = zone_mask(g["lat"], g["lon"], "core") & (g["w"] > 0)
        X = r["nvis"][core]; ww = np.repeat(g["w"][core][:, None], X.shape[1], 1)
        out.append(dict(day=day, mask=m, core_min=int(X.min()), core_pct4=float(100*(ww*(X>=4)).sum()/ww.sum()), core_mean=float((X*ww).sum()/ww.sum())))
        print(out[-1], flush=True)
json.dump(out, open(RES/"epochs.json", "w"))
