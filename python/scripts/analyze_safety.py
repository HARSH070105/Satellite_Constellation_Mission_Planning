from pathlib import Path
"""Intra-constellation close-approach scan: 1 day, 2 s steps, linear-interpolated closest approach per pair."""
import sys, json; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
RES = Path(__file__).resolve().parents[1] / 'results'; RES.mkdir(exist_ok=True)
import numpy as np
from vpnt.core import *
from vpnt import defs
def scan(shells, days=1.0, dt=2.0, chunk=150):
    el = build(shells); N = len(el["a"])
    iu, ju = np.triu_indices(N, 1)
    dmin = np.full(len(iu), np.inf)
    nsteps = int(days*86400/dt)
    prev = None
    for k0 in range(0, nsteps, chunk):
        t = (np.arange(k0, min(k0+chunk, nsteps)+1))*dt
        pos, _ = propagate(el, t)                       # [N,3,nt]
        R = pos[ju] - pos[iu]                           # [P,3,nt]
        A, B = R[:, :, :-1], R[:, :, 1:]
        D = B - A; DD = (D**2).sum(1) + 1e-12
        tau = np.clip(-(A*D).sum(1)/DD, 0, 1)
        P = A + tau[:, None, :]*D
        dmin = np.minimum(dmin, np.sqrt((P**2).sum(1)).min(1))
    sh = el["shell"]; same = sh[iu] == sh[ju]
    return dict(N=N, min_all=float(dmin.min()), min_intra=float(dmin[same].min()) if same.any() else None,
                min_inter=float(dmin[~same].min()) if (~same).any() else None,
                n_lt10=int((dmin < 10).sum()), n_lt25=int((dmin < 25).sum()), n_lt50=int((dmin < 50).sum()),
                per_shell={int(s): float(dmin[same & (sh[iu] == s)].min()) for s in np.unique(sh)})
out = {}
for name in ("proposed", "xona", "vyomic_b"):
    out[name] = scan(defs.from_name(name)); print(name, out[name], flush=True)
# what-if: proposed design but all shells forced to the SAME altitude (no stacking)
same_alt = [Shell(s.name, s.P, s.S, 1400, s.inc, s.F, s.raan_span, s.raan_off, s.ltan_hours) for s in defs.proposed()]
out["proposed_same_alt"] = scan(same_alt); print("proposed_same_alt", out["proposed_same_alt"], flush=True)
json.dump(out, open(RES/"safety.json", "w"), indent=1)
