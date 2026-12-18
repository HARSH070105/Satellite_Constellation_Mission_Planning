"""RF ISL topology study: GS -> all satellites, hops and path length (latency).

Terminals per satellite = 4.
  fixed:    fore, aft (intra-plane), cross-plane 'east' neighbour (same slot, plane p+1, same shell)
  temporary: 4th terminal, re-pointed each epoch to the link that most shortens GS->sat hop depth
             (inter-shell bridge, Walker-star seam, or shortcut).
Link feasibility: line of sight clears Earth by `clear_km`, range <= rmax_km.
"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra, breadth_first_order
from .core import RE, propagate, user_frame, C

def fixed_edges(el, shells, mode="pair"):
    """Fixed-terminal edge list (i,j,kind), kind 0=intra-plane, 1=cross-plane.
    mode 'ring' : fore+aft only (2 terminals)
    mode 'pair' : + one cross-plane link to the *paired* plane (planes 2k<->2k+1) -> 3 terminals
    mode 'grid' : + cross-plane links to both neighbours (p<->p+1 for all p) -> 4 terminals
    A cross-plane link consumes one terminal on EACH end, so 3 fixed terminals => planes must be paired."""
    idx = {(int(sh), int(pl), int(sl)): i for i, (sh, pl, sl) in enumerate(zip(el["shell"], el["plane"], el["slot"]))}
    E = []
    for sh_i, sh in enumerate(shells):
        planes = sorted({int(p) for p, s_ in zip(el["plane"], el["shell"]) if s_ == sh_i})
        for k, p in enumerate(planes):
            for s_ in range(sh.S):
                i = idx[(sh_i, p, s_)]
                E.append((i, idx[(sh_i, p, (s_ + 1) % sh.S)], 0))
                if mode == "pair" and k % 2 == 0 and k + 1 < len(planes):
                    E.append((i, idx[(sh_i, planes[k + 1], s_)], 1))
                if mode == "grid":
                    if k + 1 < len(planes) or sh.raan_span >= 359.9:
                        E.append((i, idx[(sh_i, planes[(k + 1) % len(planes)], s_)], 1))
    return E

def link_ok(pos, i, j, rmax, clear):
    p1, p2 = pos[i], pos[j]; d = p2 - p1; L = np.linalg.norm(d, axis=1)
    tau = np.clip(-np.einsum("ij,ij->i", p1, d) / np.maximum(L ** 2, 1e-9), 0, 1)
    rmin = np.linalg.norm(p1 + tau[:, None] * d, axis=1)
    return (rmin >= RE + clear) & (L <= rmax), L

def gs_vis(pos, lat, lon, mask=10.0):
    up, _, _ = user_frame(np.array([lat]), np.array([lon])); g = RE * up[0]
    d = pos - g; r = np.linalg.norm(d, axis=1)
    return np.where((d @ up[0]) / r >= np.sin(np.radians(mask)))[0], r

def analyse(el, shells, t, topo="3fixed+1", gs=(13.03, 77.57), rmax=6000., clear=100., gs_mask=10.0, rounds=3):
    """Returns per-epoch dict: reachable fraction, max/mean hops, max/mean path km, #dynamic links, link ranges."""
    N = len(el["a"]); pos_all, _ = propagate(el, t)
    mode = {"2fixed": "ring", "3fixed": "pair", "3fixed+1": "pair", "4fixed": "grid"}[topo]
    E = np.array(fixed_edges(el, shells, mode)); res = []
    deg = np.bincount(np.r_[E[:, 0], E[:, 1]], minlength=N)
    free_t0 = np.maximum(0, 4 - deg)              # spare terminals per satellite for temporary links
    for k in range(len(t)):
        pos = pos_all[:, :, k]
        ok, L = link_ok(pos, E[:, 0], E[:, 1], rmax, clear)
        ee = E[ok]; dist = L[ok]
        vis, rg = gs_vis(pos, gs[0], gs[1], gs_mask)
        n_dyn = 0
        def graph(extra_i=(), extra_j=(), extra_d=()):
            i = np.r_[ee[:, 0], list(extra_i), np.full(len(vis), N)].astype(np.int32)
            j = np.r_[ee[:, 1], list(extra_j), vis].astype(np.int32)
            d = np.r_[dist, list(extra_d), rg[vis]]
            return i, j, d
        extra = ([], [], [])
        if topo == "3fixed+1":
            free_t = free_t0.copy() if topo == '3fixed+1' else np.zeros(N, int)
            for rd in range(rounds):
                i, j, d = graph(*extra)
                G = csr_matrix((np.ones_like(d), (i, j)), shape=(N + 1, N + 1)); G = G + G.T
                hop = dijkstra(G, indices=N, unweighted=True)
                # candidate pairs: all sat pairs in range/clear with both terminals free
                free = np.where(free_t > 0)[0]
                if len(free) < 2: break
                P = pos[free]
                D = np.linalg.norm(P[:, None] - P[None], axis=2)
                iu, ju = np.triu_indices(len(free), 1)
                m = D[iu, ju] <= rmax
                iu, ju = iu[m], ju[m]
                a_, b_ = free[iu], free[ju]
                okc, Lc = link_ok(pos, a_, b_, rmax, clear)
                a_, b_, Lc = a_[okc], b_[okc], Lc[okc]
                hh = np.where(np.isinf(hop), 1e3, hop)
                gain = np.abs(hh[a_] - hh[b_]) - 1
                order = np.argsort(-gain)
                for q in order:
                    if gain[q] <= 0: break
                    u, v = a_[q], b_[q]
                    if free_t[u] <= 0 or free_t[v] <= 0: continue
                    free_t[u] -= 1; free_t[v] -= 1
                    extra[0].append(u); extra[1].append(v); extra[2].append(Lc[q]); n_dyn += 1
        i, j, d = graph(*extra)
        G = csr_matrix((d, (i, j)), shape=(N + 1, N + 1)); G = G + G.T
        Gu = csr_matrix((np.ones_like(d), (i, j)), shape=(N + 1, N + 1)); Gu = Gu + Gu.T
        hop = dijkstra(Gu, indices=N, unweighted=True)[:N]
        dkm = dijkstra(G, indices=N)[:N]
        reach = np.isfinite(hop)
        res.append(dict(reach=float(reach.mean()), hop_max=float(np.max(hop[reach])) if reach.any() else np.nan,
                        hop_mean=float(np.mean(hop[reach])) if reach.any() else np.nan,
                        km_max=float(np.max(dkm[reach])) if reach.any() else np.nan, km_mean=float(np.mean(dkm[reach])) if reach.any() else np.nan,
                        n_gs=int(len(vis)), n_dyn=n_dyn, fixed_up=float(100*ok.mean()),
                        lmin=float(dist.min()), lmax=float(dist.max()), lmean=float(dist.mean())))
    return res
