import numpy as np
from .core import *

_G = {}
def grid():
    if not _G:
        la, lo, w = equal_area_grid(7.5, 40)
        ila, ilo = india_grid(4.0)
        _G.update(lat=np.r_[la, ila], lon=np.r_[lo, ilo], w=np.r_[w, np.zeros(len(ila))], n_g=len(la))
    return _G

def quick(shells, masks=(10, 15), t=None, active=None):
    g = grid(); t = np.arange(0, 24*3600, 300.) if t is None else t
    el = build(shells); out = {}
    for m in masks:
        r = evaluate(el, g["lat"], g["lon"], t, m, dop=False, doppler=False, active=active)
        w = g["w"]; zs = {}
        for z in ("core", "ext", "india", "global", "polar"):
            zm = zone_mask(g["lat"], g["lon"], z)
            if z == "india":
                ww = np.ones(zm.sum()); X = r["nvis"][zm]
                zs[z] = dict(mean=X.mean(), min=int(X.min()), pct4=100*(X >= 4).mean(), loc_worst=100*(X >= 4).mean(1).min(), p5=np.percentile(X, 5))
            else:
                zm = zm & (w > 0); X = r["nvis"][zm]; ww = w[zm]
                tw = np.repeat(ww[:, None], X.shape[1], 1)
                zs[z] = dict(mean=(X*tw).sum()/tw.sum(), min=int(X.min()), pct4=100*(tw*(X >= 4)).sum()/tw.sum(),
                             loc_worst=100*(X >= 4).mean(1).min(), p5=wquantile(X.ravel().astype(float), tw.ravel(), .05))
        out[m] = zs
    return out
