from pathlib import Path
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
from vpnt.core import *
from vpnt import defs, isl
shells = defs.proposed(); el = build(shells)
t = np.arange(0, 6*3600, 900.)        # 24 epochs over 6 h
out = {}
for rmax in (5000., 6500.):
  for topo in ("2fixed", "3fixed", "3fixed+1", "4fixed"):
    r = isl.analyse(el, shells, t, topo, rmax=rmax)
    f = lambda k: np.array([x[k] for x in r], float)
    s = dict(reach_min=100*np.nanmin(f("reach")), reach_mean=100*np.nanmean(f("reach")), hop_max_worst=np.nanmax(f("hop_max")), hop_max_mean=np.nanmean(f("hop_max")),
             hop_mean=np.nanmean(f("hop_mean")), km_max_worst=np.nanmax(f("km_max")), ms_max=np.nanmax(f("km_max"))/C*1e3, km_mean=np.nanmean(f("km_mean")),
             n_gs_min=int(np.min(f("n_gs"))), n_dyn_mean=np.mean(f("n_dyn")), fixed_up=np.mean(f("fixed_up")), lmax=np.max(f("lmax")), lmin=np.min(f("lmin")), lmean=np.mean(f("lmean")))
    out[f"{topo}@{int(rmax)}"] = s
    print(f"{topo:9s} rmax={rmax:.0f}", {k: round(float(v), 2) for k, v in s.items()}, flush=True)
json.dump(out, open(RES/"isl.json", "w"), indent=1)
