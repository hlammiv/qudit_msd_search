"""Correlated gap decoder with per-shot edge weights through fusion-blossom (2026-12-10).

corr_escape.CorrGap reweights the main sector by rewriting edge weights in the pymatching graphs, and pymatching rebuilds
its search structures after any edge change (~13 ms per level graph at the escape size, ~95% of the correlated decode).
CorrGapFB solves the same forced-parity matchings on the same graphs with fusion-blossom (exact minimum-weight perfect
matching), passing the reweighted edges as per-syndrome dynamic weights, so nothing is rebuilt.  The reweighting rule,
the forced-parity gap, the float weight sums and the charge walk (PeelDecoder._walk_edges) are those of CorrGap; only the
matcher differs.  fusion-blossom needs even integer weights: w -> 2 round(w * SCALE / 2).  Ties between distinct
matchings can resolve differently from pymatching, so the two agree shot by shot except at near-ties (validated in
fb_validate.py).

Drop-in: CorrGapFB(dem_main, dem_other, J, p) has the same decode / other_used / n_changed / last_level_gaps as CorrGap.
"""
import math

import numpy as np

from primepower_msd import surface_zd as SZ
from primepower_msd.surface_zd import PeelDecoder

SCALE = 1 << 16


def _int_w(w):
    return 2 * int(round(w * SCALE / 2))


class CorrGapFB:
    def __init__(self, dem_main, dem_other, J, p, cap=0.45, other=None):
        import fusion_blossom as fb
        self.fb = fb
        self.base = PeelDecoder(dem_main, p, gap=True)      # charge walk, potentials, trace; its pymatching graphs are not decoded
        self.other = other if other is not None else PeelDecoder(dem_other, p)
        self.p, self.cap, self.n = p, cap, dem_main.n_det
        self.k = self.base.k
        self.edges = dem_main.edges
        self.labels = [SZ.boundary_potential(dem_main, lev)[1] for lev in range(self.k)]
        n = self.n
        self.solvers, self.eidx, self.ekey, self.w0 = [], [], [], []
        for lev in range(self.k):
            MG = self.base.gap_matchers[lev]
            nv = MG.num_nodes                     # 0..n+2 regular; one virtual vertex for pymatching's boundary
            virt = nv
            wedges, idx, keys, w0 = [], {}, [], {}
            for u, v, dt in MG.edges():
                key = (u, -1) if v is None else ((u, v) if u < v else (v, u))
                w = dt["weight"]
                idx[key] = len(wedges); keys.append(key); w0[key] = w
                wedges.append((u, virt if v is None else v, _int_w(w)))
            init = fb.SolverInitializer(nv + 1, wedges, [virt])
            self.solvers.append(fb.SolverSerial(init))
            self.eidx.append(idx); self.ekey.append(keys); self.w0.append(w0)
        Pf = {k: sum(e["P"]) for k, e in dem_other.edges.items()}
        self.inv = {}
        for (mk, lev), dct in J.items():
            for ok, j in dct.items():
                if Pf.get(ok, 0) > 0:
                    self.inv.setdefault(ok, []).append((mk, lev, j / Pf[ok] - p * j))
        self.n_changed = []

    def _w(self, P):
        P = min(max(P, 1e-300), self.cap)
        return math.log((1 - P) / P)

    def other_used(self, sig_other):
        self.other.trace = []
        self.other.decode(sig_other)
        used = set(k for k, _ in self.other.trace)
        self.other.trace = None
        return used

    def _gkey(self, lev, mk):
        a, b = mk
        if b == -1:
            b = self.n + self.labels[lev][mk]
        return (a, b) if a < b else (b, a)

    def decode(self, sig_main, sig_other, used=None):
        if used is None:
            used = self.other_used(sig_other)
        delta = {}
        for ok in used:
            for mk, lev, dj in self.inv.get(ok, ()):
                delta[(mk, lev)] = delta.get((mk, lev), 0.0) + dj
        self.n_changed.append(len(delta))
        over = [dict() for _ in range(self.k)]          # per level: graph key -> float weight
        for (mk, lev), dj in delta.items():
            over[lev][self._gkey(lev, mk)] = self._w(self.p * self.edges[mk]["P"][lev] + dj)
        return self._decode(sig_main, over)

    def _decode(self, sigma, over):
        """PeelDecoder.decode (gap branch) with matchings from fusion-blossom and per-level weight overrides.  The charge walk
        appends to self.base.trace when the caller has set it to a list (corr_csum.CorrSeq reads the traversed edges)."""
        fb = self.fb
        d, B, base = self.base.d, self.n, self.base
        sigma = sigma.copy()
        obs = 0
        gap_min = math.inf
        self.last_level_gaps = [math.inf] * self.k
        for lev in range(self.k):
            binsyn = ((sigma >> lev) & 1).astype(np.uint8)
            if not binsyn.any():
                continue
            ov, w0, eidx, ekey = over[lev], self.w0[lev], self.eidx[lev], self.ekey[lev]
            dyn = [(eidx[key], _int_w(w)) for key, w in ov.items()]
            par = int(binsyn.sum() % 2)
            ev0 = np.flatnonzero(binsyn).tolist()
            sols = []
            S = self.solvers[lev]
            for s1 in (0, 1):
                s0 = (par + s1) % 2
                ev = ev0 + [B + i for i, v in enumerate((s0, s1)) if v]
                S.solve(fb.SyndromePattern(ev, dynamic_weights=dyn))
                sub = S.subgraph()
                S.clear()
                keys = [ekey[i] for i in sub]
                w = sum(ov.get(kk, w0[kk]) for kk in keys)
                sols.append((w, keys))
            sols.sort(key=lambda t: t[0])
            gap = sols[1][0] - sols[0][0]
            gap_min = min(gap_min, gap)
            self.last_level_gaps[lev] = gap
            E = np.array([[u, v] for u, v in sols[0][1]], dtype=np.int64).reshape(-1, 2)
            obs, sigma, ok = base._walk_edges(lev, E, binsyn, sigma, obs)
            if not ok:
                return obs % d, 0.0
        return obs % d, (gap_min if gap_min < math.inf else 0.0)
