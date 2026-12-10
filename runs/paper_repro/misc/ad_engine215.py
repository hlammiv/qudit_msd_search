"""Fast exact-ish A_5 engine for punctured RM_3(r=3, m=5) qutrit codes [[215,28,5]]_3, built for a
swap hill climb on the puncture set S (|S| = 28).

Identity (STRUCTURED_AD.md sec. 1): with U = complement of S and the dual RM code C = RM_3(6,5),
    d = min_{c != 0} |supp c cap U|,   A_d = #{c in C : |supp c cap U| = d}.

K(S) = every codeword c of C (up to scalar) whose minimal affine span has dim j <= 4 and whose
survivor weight k_c = |supp c cap U| <= 6.  Sound pruning (min full-span weights 9, 12, 15 for
j = 2, 3, 4; STRUCTURED_AD / _min_span_weight):
    j=2  2-flat indicators, need |S cap F| >= 3
    j=3  full-span words of RM_3(2,3) (enumerated exhaustively, 3^10 words), need |S cap F| >= 6
    j=4  full-span words of RM_3(4,4) via per-flat MITM on the survivors (weights 3..6),
         need |S cap F| >= 9; cached by (flat, S cap F)
From K, A_5 (span<=4 part) = 2 * #{k_c = 5} and, for every swap (a in S -> b in U), the exact change
of that quantity and the number of weight-4 words it would create (vectorised delta matrices).
Span-5 words (weight >= 18, so |supp cap S| >= 13) are NOT tracked; the final certificate is an
independent full MITM on the 23 x 215 parity check (certify215.py).
"""
from __future__ import annotations

import itertools

import numpy as np

from qmsd.reedmuller import points, rm_generator
from qmsd.structured_ad import _flats, _mitm, _null_space, _rank, _systematic_lift

P, M, R = 3, 5, 3
RT = M * (P - 1) - R - 1          # 6
NPTS = P ** M                      # 243
PTS = points(M, P)

F2 = np.array(list(_flats(M, 2, P)), dtype=np.int64)    # 32670 x 9
F3 = np.array(list(_flats(M, 3, P)), dtype=np.int64)    # 10890 x 27
F4 = np.array(list(_flats(M, 4, P)), dtype=np.int64)    # 363 x 81
GR = np.asarray(rm_generator(R, M, P)).astype(np.int64) % P   # 51 x 243 (for the full-rank check)


def _local_fullspan(rr, j):
    G = np.asarray(rm_generator(rr, j, P)).astype(np.int64) % P
    msgs = np.array(list(itertools.product(range(P), repeat=G.shape[0])), dtype=np.int64)
    cw = (msgs @ G) % P
    lp = points(j, P)
    keep = []
    for c in cw:
        nz = np.nonzero(c)[0]
        if nz.size == 0 or c[nz[0]] != 1:          # one representative per scalar class
            continue
        Q = lp[nz]
        if _rank((Q[1:] - Q[0]) % P, P) == j:
            keep.append(c != 0)
    return np.array(keep, dtype=bool)


import os as _os
_L3F = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "L3_cache.npy")
if _os.path.exists(_L3F):
    L3 = np.load(_L3F)
else:
    L3 = _local_fullspan(RT - 2 * (P - 1), 3)      # RM_3(2,3): 29485 x 27 full-span supports (up to scalar)
    np.save(_L3F, L3)
G4 = np.asarray(rm_generator(RT - (P - 1), 4, P)).astype(np.int64) % P   # RM_3(4,4): 50 x 81
_cache4: dict = {}


_COMBO_CACHE: dict = {}


def _half(Hc, t, pow3):
    """All t-subsets x nonzero coefficient patterns: (keys, negkeys, combos (N,t), coefs (N,t))."""
    n = Hc.shape[1]
    ck = (n, t)
    if ck not in _COMBO_CACHE:
        cmb = np.array(list(itertools.combinations(range(n), t)), dtype=np.int64).reshape(-1, t)
        pats = np.array(list(itertools.product(range(1, P), repeat=t)), dtype=np.int64).reshape(-1, t)
        _COMBO_CACHE[ck] = (np.repeat(cmb, len(pats), 0), np.tile(pats, (len(cmb), 1)).astype(np.int16))
    combos, coefs = _COMBO_CACHE[ck]
    HT = Hc.T.astype(np.int16)
    syn = HT[combos[:, 0]] * coefs[:, 0:1]
    for i in range(1, t):
        syn += HT[combos[:, i]] * coefs[:, i:i + 1]
    syn %= P
    key = syn.astype(np.int64) @ pow3
    neg = ((P - syn) % P).astype(np.int64) @ pow3
    return key, neg, combos, coefs


def kernel_words(Hc, wmax=6, wmin=1):
    """Every word of ker(Hc) over F_3 with weight wmin..wmax (all scalar multiples), exact integer keys.
    Unique split: left = the floor(w/2) smallest support positions, right = the rest (max(left) < min(right))."""
    r, n = Hc.shape
    assert r <= 39
    pow3 = (P ** np.arange(r)).astype(np.int64)
    halves = {t: _half(Hc, t, pow3) for t in range(1, (wmax + 1) // 2 + 1)}
    sorted_h = {}
    found = []
    for w in range(wmin, wmax + 1):
        t1 = w // 2; t2 = w - t1
        Rk, Rneg, Rc, Rf = halves[t2]
        if t1 == 0:
            for j in np.nonzero(Rk == 0)[0]:
                found.append((tuple(Rc[j]), tuple(Rf[j])))
            continue
        if t1 not in sorted_h:
            Lk = halves[t1][0]; order = np.argsort(Lk, kind="stable"); sorted_h[t1] = (order, Lk[order])
        order, Lks = sorted_h[t1]
        Lc, Lf = halves[t1][2], halves[t1][3]
        lo = np.searchsorted(Lks, Rneg, "left"); hi = np.searchsorted(Lks, Rneg, "right")
        cnt = hi - lo
        m = cnt > 0
        if not m.any():
            continue
        starts, counts = lo[m], cnt[m]
        ridx = np.repeat(np.nonzero(m)[0], counts)
        offs = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
        lidx = order[np.repeat(starts, counts) + offs]
        ok = Lc[lidx, -1] < Rc[ridx, 0]
        for li, ri in zip(lidx[ok], ridx[ok]):
            found.append((tuple(Lc[li]) + tuple(Rc[ri]), tuple(int(x) for x in Lf[li]) + tuple(int(x) for x in Rf[ri])))
    return found


def _flat4_words(fi, smask_local):
    """Full-span words of the 4-flat fi with survivor weight 3..6.  Returns list of global bool supports."""
    key = (fi, smask_local.tobytes())
    if key in _cache4:
        return _cache4[key]
    colmap = F4[fi]
    survpos = np.nonzero(~smask_local)[0]
    Gs = G4[:, survpos]
    H = _null_space(Gs, P)
    out, seen = [], set()
    if H.shape[0] > 0:
        piv, T = _systematic_lift(Gs, G4, P)
        prow = {int(c): r for r, c in enumerate(piv)}
        for sup, vals in kernel_words(H, 6, 3):
            if True:
                cp = np.zeros(G4.shape[0], dtype=np.int64)
                for i, v in zip(sup, vals):
                    r = prow.get(int(i))
                    if r is not None:
                        cp[r] = v % P
                full = (cp @ T) % P
                nz = np.nonzero(full)[0]
                inv = pow(int(full[nz[0]]), -1, P)
                rep = tuple(((full * inv) % P).tolist())
                if rep in seen:
                    continue
                seen.add(rep)
                Q = PTS[colmap[nz]]
                if _rank((Q[1:] - Q[0]) % P, P) != 4:
                    continue
                g = np.zeros(NPTS, dtype=bool)
                g[colmap[nz]] = True
                out.append(g)
    else:
        raise RuntimeError("4-flat restricted code is the full space; not handled")
    _cache4[key] = out
    return out


def full_rank(S_idx):
    return _rank(GR[:, np.asarray(sorted(S_idx))], P) == len(S_idx)


def enumerate_K(Sb, use4=True, s4min=9):
    """Sb: bool[243] puncture indicator.  Returns (Kmat bool[|K|,243], span dims)."""
    rows, dims = [], []
    s2 = Sb[F2].sum(1)
    for i in np.nonzero(s2 >= 3)[0]:
        g = np.zeros(NPTS, dtype=bool); g[F2[i]] = True
        rows.append(g); dims.append(2)
    s3 = Sb[F3].sum(1)
    for i in np.nonzero(s3 >= 6)[0]:
        m = Sb[F3[i]]
        k = (L3 & ~m).sum(1)
        for c in L3[k <= 6]:
            g = np.zeros(NPTS, dtype=bool); g[F3[i][c]] = True
            rows.append(g); dims.append(3)
    s4 = Sb[F4].sum(1)
    for i in (np.nonzero(s4 >= s4min)[0] if use4 else []):
        for g in _flat4_words(int(i), Sb[F4[i]]):
            rows.append(g); dims.append(4)
    if not rows:
        return np.zeros((0, NPTS), dtype=bool), np.zeros(0, dtype=np.int64)
    return np.array(rows), np.array(dims)


def evaluate(Sb, with_delta=True, use4=True, s4min=9):
    K, dims = enumerate_K(Sb, use4, s4min)
    Ub = ~Sb
    k = (K & Ub).sum(1) if K.size else np.zeros(0, dtype=np.int64)
    A5 = int(2 * (k == 5).sum())
    nviol = int((k <= 4).sum())
    res = {"A5_span_le4": A5, "violations": nviol, "K": int(K.shape[0]),
           "dim_hist": {int(j): int(2 * ((dims == j) & (k == 5)).sum()) for j in (2, 3, 4)}}
    if not with_delta:
        return res
    Sidx = np.nonzero(Sb)[0]; Uidx = np.nonzero(Ub)[0]
    Rm = K[:, Sidx].astype(np.float64)
    Um = K[:, Uidx].astype(np.float64)
    f = lambda kk: 2.0 * (kk == 5)
    alpha = f(k + 1) - f(k)
    beta = f(k - 1) - f(k)
    dA = (Rm.T @ alpha)[:, None] + (Um.T @ beta)[None, :] - Rm.T @ ((alpha + beta)[:, None] * Um)
    e5 = (k == 5).astype(np.float64)
    V = (Um.T @ e5)[None, :] - Rm.T @ (e5[:, None] * Um)
    res.update(Sidx=Sidx, Uidx=Uidx, dA=np.rint(dA).astype(np.int64), V=np.rint(V).astype(np.int64))
    return res
