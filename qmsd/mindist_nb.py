"""Numba-accelerated meet-in-the-middle weight-d existence kernel for qmsd.mindist.

Same algorithm as the numpy ``_weight_d_exists`` (split d = a + b, halves of size <= 3, match
left syndromes against negated right syndromes by a 64-bit polynomial hash, verify every hash
collision on disjoint supports by an exact F_p rank test), but fused into nopython loops:

  * no ``(r, N)`` syndrome intermediates -- each column-subset's hash is accumulated in a scalar
    loop over the r rows, killing the allocation churn that dominated ``_build_left``/``_encode``;
  * left-table supports stored as int32, not int64 -- half the memory of the giant left table
    (the p=7 wall: (p-1)^a * C(n,a) entries), so the large blocks fit a smaller RAM budget.

The kernel is SELF-CONTAINED: its hash only has to be consistent between the left build and the
right scan (both use ``_POW``), because a collision is never trusted -- it is confirmed by
``_fp_dependent`` before counting. Correctness therefore reduces to "matches brute force", which
is fuzzed in tests. Falls back to the numpy path (imported lazily by the caller) if numba is absent.
"""
from __future__ import annotations

import numpy as np

try:
    from numba import njit, prange
    HAVE_NUMBA = True
except Exception:                       # pragma: no cover - environment without numba
    HAVE_NUMBA = False
    prange = range

    def njit(*args, **kwargs):          # no-op fallback: functions stay pure-python (correct, slow)
        if args and callable(args[0]):
            return args[0]

        def deco(f):
            return f
        return deco


_HASH_BASE = 0x9E3779B97F4A7C15         # same golden-ratio multiplier as qmsd.mindist


def _powers_u64(p, r):
    """Polynomial-hash basis [B^0 .. B^(r-1)] mod 2**64 as uint64 (p unused; signature parity)."""
    out = np.empty(r, dtype=np.uint64)
    mask = (1 << 64) - 1
    v = 1
    for t in range(r):
        out[t] = np.uint64(v)
        v = (v * _HASH_BASE) & mask
    return out


@njit(cache=True)
def _inv(x, p):
    """Modular inverse of x mod p (p prime, small) by trial -- rank-verify inner use only."""
    x %= p
    for y in range(1, p):
        if (x * y) % p == 1:
            return y
    return 0


@njit(cache=True)
def _fp_dependent(H, p, lcols, rcols, a, b):
    """True iff the a+b columns (lcols[:a] then rcols[:b]) of H are F_p-linearly dependent
    (rank < a+b). Exact -- rejects hash-collision false positives, mirrors mindist._dependent."""
    r = H.shape[0]
    d = a + b
    M = np.empty((r, d), dtype=np.int64)
    for s in range(a):
        c = lcols[s]
        for t in range(r):
            M[t, s] = H[t, c] % p
    for s in range(b):
        c = rcols[s]
        for t in range(r):
            M[t, a + s] = H[t, c] % p
    rank = 0
    for col in range(d):
        piv = -1
        for row in range(rank, r):
            if M[row, col] % p != 0:
                piv = row
                break
        if piv < 0:
            continue
        if piv != rank:
            for cc in range(d):
                tmp = M[rank, cc]
                M[rank, cc] = M[piv, cc]
                M[piv, cc] = tmp
        inv = _inv(M[rank, col], p)
        for cc in range(d):
            M[rank, cc] = (M[rank, cc] * inv) % p
        for row in range(r):
            if row != rank and M[row, col] % p != 0:
                f = M[row, col]
                for cc in range(d):
                    val = (M[row, cc] - f * M[rank, cc]) % p
                    if val < 0:
                        val += p
                    M[row, cc] = val
        rank += 1
        if rank == r:
            break
    return rank < d


@njit(cache=True)
def _build_left(H, p, a, powers):
    """All a-subsets (sorted cols) x all nonzero coeff tuples -> (codes_sorted, supp_sorted).
    supp is int32[N, a] (compact); codes is uint64[N]. Fused hash, no (r,N) intermediate."""
    r, n = H.shape
    if a == 1:
        nsub = n
    elif a == 2:
        nsub = n * (n - 1) // 2
    else:
        nsub = n * (n - 1) * (n - 2) // 6
    ncoef = (p - 1) ** a
    N = nsub * ncoef
    codes = np.empty(N, dtype=np.uint64)
    supp = np.empty((N, a), dtype=np.int32)
    idx = 0
    if a == 1:
        for j in range(n):
            for c1 in range(1, p):
                h = np.uint64(0)
                for t in range(r):
                    v = (c1 * H[t, j]) % p
                    h = h + powers[t] * np.uint64(v)
                codes[idx] = h
                supp[idx, 0] = j
                idx += 1
    elif a == 2:
        for j in range(n):
            for k in range(j + 1, n):
                for c1 in range(1, p):
                    for c2 in range(1, p):
                        h = np.uint64(0)
                        for t in range(r):
                            v = (c1 * H[t, j] + c2 * H[t, k]) % p
                            h = h + powers[t] * np.uint64(v)
                        codes[idx] = h
                        supp[idx, 0] = j
                        supp[idx, 1] = k
                        idx += 1
    else:
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    for c1 in range(1, p):
                        for c2 in range(1, p):
                            for c3 in range(1, p):
                                h = np.uint64(0)
                                for t in range(r):
                                    v = (c1 * H[t, i] + c2 * H[t, j] + c3 * H[t, k]) % p
                                    h = h + powers[t] * np.uint64(v)
                                codes[idx] = h
                                supp[idx, 0] = i
                                supp[idx, 1] = j
                                supp[idx, 2] = k
                                idx += 1
    order = np.argsort(codes)
    return codes[order], supp[order]


@njit(cache=True)
def _probe(H, p, lcodes, lsupp, target, rcols, b):
    """Any left entry with code==target whose support is disjoint from rcols[:b] and forms a
    genuine (rank-verified) dependency? Assumes lcodes ascending (searchsorted equal-range)."""
    N = lcodes.shape[0]
    a = lsupp.shape[1]
    ii = np.searchsorted(lcodes, target)
    while ii < N and lcodes[ii] == target:
        disjoint = True
        for s in range(a):
            ls = lsupp[ii, s]
            for u in range(b):
                if ls == rcols[u]:
                    disjoint = False
                    break
            if not disjoint:
                break
        if disjoint and _fp_dependent(H, p, lsupp[ii], rcols, a, b):
            return True
        ii += 1
    return False


@njit(cache=True)
def _scan_right(H, p, b, powers, lcodes, lsupp):
    """True iff some b-subset (first coeff fixed to 1) negated-syndrome hits the left table on a
    disjoint, rank-verified support -- i.e. a genuine weight-(a+b) F_p-dependent column set."""
    r, n = H.shape
    rcols = np.empty(3, dtype=np.int32)
    if b == 1:
        for j in range(n):
            target = np.uint64(0)
            for t in range(r):
                v = H[t, j] % p
                target = target + powers[t] * np.uint64((p - v) % p)
            rcols[0] = j
            if _probe(H, p, lcodes, lsupp, target, rcols, 1):
                return True
    elif b == 2:
        for j in range(n):
            for k in range(j + 1, n):
                for c2 in range(1, p):
                    target = np.uint64(0)
                    for t in range(r):
                        v = (H[t, j] + c2 * H[t, k]) % p
                        target = target + powers[t] * np.uint64((p - v) % p)
                    rcols[0] = j
                    rcols[1] = k
                    if _probe(H, p, lcodes, lsupp, target, rcols, 2):
                        return True
    else:
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    for c2 in range(1, p):
                        for c3 in range(1, p):
                            target = np.uint64(0)
                            for t in range(r):
                                v = (H[t, i] + c2 * H[t, j] + c3 * H[t, k]) % p
                                target = target + powers[t] * np.uint64((p - v) % p)
                            rcols[0] = i
                            rcols[1] = j
                            rcols[2] = k
                            if _probe(H, p, lcodes, lsupp, target, rcols, 3):
                                return True
    return False


@njit(cache=True)
def _scan_right_b4(H, p, powers, lcodes, lsupp, i_max):
    """b=4 right stream (first coeff fixed to 1) against an a=2 left table -> weight-6 witness.
    This is the 2+4 split for d=6: only the a=2 left table is stored (fits), the weight-4 side is
    streamed with early witness-exit, so d=6 is certifiable WITHOUT the a=3 table (~TBs at n~2000).
    Full scan is C(n,4)(p-1)^3 (proving d>=7 stays infeasible); finding a weight-6 witness exits
    early. ``i_max`` bounds the leading column so a d>=7 set (no witness) can't run forever -- a
    d=6 code has weight-6 words with small leading index and is found in a modest budget. Assumes
    no weight<6 exists (call after the d<=5 search returns nothing)."""
    r, n = H.shape
    rcols = np.empty(4, dtype=np.int32)
    for i in range(min(i_max, n)):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                for l in range(k + 1, n):
                    for c2 in range(1, p):
                        for c3 in range(1, p):
                            for c4 in range(1, p):
                                target = np.uint64(0)
                                for t in range(r):
                                    v = (H[t, i] + c2 * H[t, j] + c3 * H[t, k] + c4 * H[t, l]) % p
                                    target = target + powers[t] * np.uint64((p - v) % p)
                                rcols[0] = i; rcols[1] = j; rcols[2] = k; rcols[3] = l
                                if _probe(H, p, lcodes, lsupp, target, rcols, 4):
                                    return True
    return False


@njit(cache=True, parallel=True)
def _scan_right_b4_parallel(H, p, powers, lcodes, lsupp, i_lo, i_hi, found, witness):
    """Thread-parallel b=4 stream over leading columns i in [i_lo, i_hi) against an a=2 left
    table.  ``found`` (int64[1]) is a shared stop flag: once a witness is verified every thread
    skips the rest of its work; ``witness`` (int32[6]) receives the 6 columns.  Same verdict as
    ``_scan_right_b4`` restricted to that range of leading columns."""
    r, n = H.shape
    N = lcodes.shape[0]
    for i in prange(i_lo, min(i_hi, n)):
        rcols = np.empty(4, dtype=np.int32)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for k in range(j + 1, n):
                for l in range(k + 1, n):
                    for c2 in range(1, p):
                        for c3 in range(1, p):
                            for c4 in range(1, p):
                                target = np.uint64(0)
                                for t in range(r):
                                    v = (H[t, i] + c2 * H[t, j] + c3 * H[t, k] + c4 * H[t, l]) % p
                                    target = target + powers[t] * np.uint64((p - v) % p)
                                ii = np.searchsorted(lcodes, target)
                                while ii < N and lcodes[ii] == target:
                                    l1 = lsupp[ii, 0]
                                    l2 = lsupp[ii, 1]
                                    if (l1 != i and l1 != j and l1 != k and l1 != l and l2 != i
                                            and l2 != j and l2 != k and l2 != l):
                                        rcols[0] = i; rcols[1] = j; rcols[2] = k; rcols[3] = l
                                        if _fp_dependent(H, p, lsupp[ii], rcols, 2, 4):
                                            found[0] = 1
                                            witness[0] = l1; witness[1] = l2; witness[2] = i
                                            witness[3] = j; witness[4] = k; witness[5] = l
                                    ii += 1
    return found[0] != 0


def weight6_witness_parallel(H, p, i_max=None, block=16, log=None, method="index"):
    """Weight-6 witness via the 2+4 split with the b=4 stream thread-parallel over leading
    columns, in blocks of ``block`` columns (early exit at the first witness).  Returns the 6
    witness columns (list) or None if no weight-6 word has leading column < i_max.  Assumes no
    weight < 6.  ``log`` is an optional callable(i_lo, i_hi, seconds).  ``method``: "index"
    (bucket-indexed scan, default) or "searchsorted" (original per-probe binary search)."""
    import time as _time

    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if n < 6:
        return None
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left(H, p, 2, powers)
    if lcodes.shape[0] == 0:
        return None
    if fast:
        bstart, shift = _left_index(lcodes)
    found = np.zeros(1, dtype=np.int64)
    witness = np.full(6, -1, dtype=np.int32)
    i_max = n if i_max is None else int(i_max)
    for i_lo in range(0, i_max, block):
        t0 = _time.time()
        if fast:
            hit = _scan_right_b4_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness,
                                     i_lo, min(i_lo + block, i_max))
        else:
            hit = _scan_right_b4_parallel(H, p, powers, lcodes, lsupp, i_lo, min(i_lo + block, i_max),
                                          found, witness)
        if log is not None:
            log(i_lo, min(i_lo + block, i_max), _time.time() - t0)
        if hit:
            return [int(c) for c in witness]
    return None


@njit(cache=True)
def _build_left3_norm(H, p, powers):
    """All 3-subsets x coefficient patterns with the FIRST coefficient fixed to 1 ((p-1)^2 per
    subset): (codes uint64[N] sorted, supp int32[N,3]).  Scalar classes only, so the table is
    (p-1)x smaller than the full one; the right side must then carry all (p-1)^3 patterns."""
    r, n = H.shape
    N = (n * (n - 1) * (n - 2) // 6) * (p - 1) * (p - 1)
    codes = np.empty(N, dtype=np.uint64)
    supp = np.empty((N, 3), dtype=np.int32)
    idx = 0
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                for c2 in range(1, p):
                    for c3 in range(1, p):
                        h = np.uint64(0)
                        for t in range(r):
                            v = (H[t, a] + c2 * H[t, b] + c3 * H[t, c]) % p
                            h = h + powers[t] * np.uint64(v)
                        codes[idx] = h
                        supp[idx, 0] = a
                        supp[idx, 1] = b
                        supp[idx, 2] = c
                        idx += 1
    order = np.argsort(codes)
    return codes[order], supp[order]


@njit(cache=True, parallel=True)
def _scan_right3_full(H, p, powers, lcodes, lsupp, found, witness):
    """Thread-parallel right 3-subsets with ALL (p-1)^3 coefficient patterns against the
    normalised left-3 table: weight-6 witness (3+3 split).  Shared stop flag as in the b=4 scan."""
    r, n = H.shape
    N = lcodes.shape[0]
    for i in prange(n):
        rcols = np.empty(3, dtype=np.int32)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for k in range(j + 1, n):
                for c1 in range(1, p):
                    for c2 in range(1, p):
                        for c3 in range(1, p):
                            target = np.uint64(0)
                            for t in range(r):
                                v = (c1 * H[t, i] + c2 * H[t, j] + c3 * H[t, k]) % p
                                target = target + powers[t] * np.uint64((p - v) % p)
                            ii = np.searchsorted(lcodes, target)
                            while ii < N and lcodes[ii] == target:
                                l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                if (l1 != i and l1 != j and l1 != k and l2 != i and l2 != j
                                        and l2 != k and l3 != i and l3 != j and l3 != k):
                                    rcols[0] = i; rcols[1] = j; rcols[2] = k
                                    if _fp_dependent(H, p, lsupp[ii], rcols, 3, 3):
                                        found[0] = 1
                                        witness[0] = l1; witness[1] = l2; witness[2] = l3
                                        witness[3] = i; witness[4] = j; witness[5] = k
                                ii += 1
    return found[0] != 0


@njit(cache=True)
def _build_left3_norm_coef(H, p, powers):
    """As ``_build_left3_norm`` but also returns the two free coefficients int8[N,2]."""
    r, n = H.shape
    N = (n * (n - 1) * (n - 2) // 6) * (p - 1) * (p - 1)
    codes = np.empty(N, dtype=np.uint64)
    supp = np.empty((N, 3), dtype=np.int32)
    coef = np.empty((N, 2), dtype=np.int8)
    idx = 0
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                for c2 in range(1, p):
                    for c3 in range(1, p):
                        h = np.uint64(0)
                        for t in range(r):
                            v = (H[t, a] + c2 * H[t, b] + c3 * H[t, c]) % p
                            h = h + powers[t] * np.uint64(v)
                        codes[idx] = h
                        supp[idx, 0] = a; supp[idx, 1] = b; supp[idx, 2] = c
                        coef[idx, 0] = c2; coef[idx, 1] = c3
                        idx += 1
    order = np.argsort(codes)
    return codes[order], supp[order], coef[order]


@njit(cache=True, parallel=True)
def _census_weight6_3x3(H, H1, p, powers, lcodes, lsupp, lcoef):
    """Full 3+3 census: every hash hit verified exactly, classified against H1.  Each scalar
    class of a weight-6 word is found once per 3-subset used as the left half, i.e. 20 times
    (left pattern normalised, right carries all (p-1)^3 patterns), when no weight <= 5 exists.
    Returns (fails int64[n, k] by leading right column, found int64[n])."""
    r, n = H.shape
    k = H1.shape[0]
    N = lcodes.shape[0]
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(n):
        for j in range(i + 1, n):
            for kk in range(j + 1, n):
                for c1 in range(1, p):
                    for c2 in range(1, p):
                        for c3 in range(1, p):
                            target = np.uint64(0)
                            for t in range(r):
                                v = (c1 * H[t, i] + c2 * H[t, j] + c3 * H[t, kk]) % p
                                target = target + powers[t] * np.uint64((p - v) % p)
                            ii = np.searchsorted(lcodes, target)
                            while ii < N and lcodes[ii] == target:
                                l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                if (l1 != i and l1 != j and l1 != kk and l2 != i and l2 != j
                                        and l2 != kk and l3 != i and l3 != j and l3 != kk):
                                    a2 = lcoef[ii, 0]; a3 = lcoef[ii, 1]
                                    ok = True
                                    for t in range(r):
                                        if (H[t, l1] + a2 * H[t, l2] + a3 * H[t, l3] + c1 * H[t, i]
                                                + c2 * H[t, j] + c3 * H[t, kk]) % p != 0:
                                            ok = False
                                            break
                                    if ok:
                                        found[i] += 1
                                        for o in range(k):
                                            if (H1[o, l1] + a2 * H1[o, l2] + a3 * H1[o, l3]
                                                    + c1 * H1[o, i] + c2 * H1[o, j]
                                                    + c3 * H1[o, kk]) % p != 0:
                                                fails[i, o] += 1
                                ii += 1
    return fails, found


def count_weight6_per_output(G0, H1, p, method="index"):
    """Per-output census of the weight-6 vectors of ker(G0) by the 3+3 split (left table
    C(n,3)(p-1)^2 entries, ~23 B each): (L_6, n_classes, fails_per_output), conventions as in
    ``count_weight5_per_output``.  Requires d(G0) >= 6; the 20-fold multiplicity is asserted.
    ``method``: "index" (bucket-indexed scan, default) or "searchsorted" (original kernel)."""
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(G0, dtype=np.int64) % p)
    H1 = np.ascontiguousarray(np.asarray(H1, dtype=np.int64) % p)
    r, n = H.shape
    powers = _powers_u64(p, r)
    lcodes, lsupp, lcoef = _build_left3_norm_coef(H, p, powers)
    if fast:
        bstart, shift = _left_index(lcodes)
        fails, found = _census_weight6_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift, 0, n)
    else:
        fails, found = _census_weight6_3x3(H, H1, p, powers, lcodes, lsupp, lcoef)
    total = int(found.sum())
    per_output = fails.sum(axis=0)
    assert total % 20 == 0 and (per_output % 20 == 0).all(), \
        "weight-6 hits not in groups of 20: a weight <= 5 dependency exists (d < 6)"
    per_output = per_output // 20 * (p - 1)
    return float(per_output.mean()), total // 20, per_output


@njit(cache=True, parallel=True)
def _census_weight7_3x4(H, H1, p, powers, lcodes, lsupp, lcoef, i_lo, i_hi):
    """Full 3+4 census over right 4-subsets with leading column in [i_lo, i_hi): every hash hit
    verified exactly and classified against H1.  Each scalar class of a weight-7 word is found
    once per 3-subset used as the left half, i.e. C(7,3) = 35 times (left pattern normalised,
    right carries all (p-1)^4 patterns), when no weight <= 6 word exists.
    Returns (fails int64[n, k] by leading right column, found int64[n])."""
    r, n = H.shape
    k = H1.shape[0]
    N = lcodes.shape[0]
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(i_lo, i_hi):
        for j in range(i + 1, n):
            for kk in range(j + 1, n):
                for ll in range(kk + 1, n):
                    for c1 in range(1, p):
                        for c2 in range(1, p):
                            for c3 in range(1, p):
                                for c4 in range(1, p):
                                    target = np.uint64(0)
                                    for t in range(r):
                                        v = (c1 * H[t, i] + c2 * H[t, j] + c3 * H[t, kk] + c4 * H[t, ll]) % p
                                        target = target + powers[t] * np.uint64((p - v) % p)
                                    ii = np.searchsorted(lcodes, target)
                                    while ii < N and lcodes[ii] == target:
                                        l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                        if (l1 != i and l1 != j and l1 != kk and l1 != ll and l2 != i and l2 != j
                                                and l2 != kk and l2 != ll and l3 != i and l3 != j and l3 != kk and l3 != ll):
                                            a2 = lcoef[ii, 0]; a3 = lcoef[ii, 1]
                                            ok = True
                                            for t in range(r):
                                                if (H[t, l1] + a2 * H[t, l2] + a3 * H[t, l3] + c1 * H[t, i]
                                                        + c2 * H[t, j] + c3 * H[t, kk] + c4 * H[t, ll]) % p != 0:
                                                    ok = False
                                                    break
                                            if ok:
                                                found[i] += 1
                                                for o in range(k):
                                                    if (H1[o, l1] + a2 * H1[o, l2] + a3 * H1[o, l3]
                                                            + c1 * H1[o, i] + c2 * H1[o, j]
                                                            + c3 * H1[o, kk] + c4 * H1[o, ll]) % p != 0:
                                                        fails[i, o] += 1
                                        ii += 1
    return fails, found


def count_weight7_per_output(G0, H1, p, block=16, log=None, method="index", start=0, state=None, save=None):
    """Per-output census of the weight-7 vectors of ker(G0) by the 3+4 split (left table
    C(n,3)(p-1)^2 entries; right stream C(n,4)(p-1)^4 probes, processed in blocks of ``block``
    leading columns with an optional ``log(lo, hi, seconds)`` callback): (L_7, n_classes,
    fails_per_output), conventions as in ``count_weight5_per_output``.  Requires d(G0) >= 7; the
    35-fold multiplicity is asserted.  ``method``: "index" (default) or "searchsorted"."""
    import time as _time
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(G0, dtype=np.int64) % p)
    H1 = np.ascontiguousarray(np.asarray(H1, dtype=np.int64) % p)
    r, n = H.shape
    powers = _powers_u64(p, r)
    lcodes, lsupp, lcoef = _build_left3_norm_coef(H, p, powers)
    if fast:
        bstart, shift = _left_index(lcodes)
    fails = np.zeros((n, H1.shape[0]), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    if state is not None:                     # resume: (fails, found) saved after the blocks before ``start``
        fails[:] = state[0]; found[:] = state[1]
    for lo in range(int(start), n, block):
        t0 = _time.time()
        if fast:
            f, g = _census_weight7_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift,
                                       lo, min(lo + block, n))
        else:
            f, g = _census_weight7_3x4(H, H1, p, powers, lcodes, lsupp, lcoef, lo, min(lo + block, n))
        fails += f
        found += g
        if log is not None:
            log(lo, min(lo + block, n), _time.time() - t0, int(found.sum()))
        if save is not None:                  # checkpoint callback: save(next_start, fails, found)
            save(min(lo + block, n), fails, found)
    total = int(found.sum())
    per_output = fails.sum(axis=0)
    assert total % 35 == 0 and (per_output % 35 == 0).all(), \
        "weight-7 hits not in groups of 35: a weight <= 6 dependency exists (d < 7)"
    per_output = per_output // 35 * (p - 1)
    return float(per_output.mean()), total // 35, per_output


@njit(cache=True, parallel=True)
def _scan_right4_full(H, p, powers, lcodes, lsupp, i_lo, i_hi, found, witness):
    """Thread-parallel right 4-subsets (leading column in [i_lo, i_hi)) with ALL (p-1)^4 patterns
    against the normalised left-3 table: weight-7 witness (3+4 split), shared stop flag."""
    r, n = H.shape
    N = lcodes.shape[0]
    for i in prange(i_lo, min(i_hi, n)):
        rcols = np.empty(4, dtype=np.int32)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for k in range(j + 1, n):
                for l in range(k + 1, n):
                    for c1 in range(1, p):
                        for c2 in range(1, p):
                            for c3 in range(1, p):
                                for c4 in range(1, p):
                                    target = np.uint64(0)
                                    for t in range(r):
                                        v = (c1 * H[t, i] + c2 * H[t, j] + c3 * H[t, k] + c4 * H[t, l]) % p
                                        target = target + powers[t] * np.uint64((p - v) % p)
                                    ii = np.searchsorted(lcodes, target)
                                    while ii < N and lcodes[ii] == target:
                                        l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                        if (l1 != i and l1 != j and l1 != k and l1 != l and l2 != i and l2 != j
                                                and l2 != k and l2 != l and l3 != i and l3 != j and l3 != k and l3 != l):
                                            rcols[0] = i; rcols[1] = j; rcols[2] = k; rcols[3] = l
                                            if _fp_dependent(H, p, lsupp[ii], rcols, 3, 4):
                                                found[0] = 1
                                                witness[0] = l1; witness[1] = l2; witness[2] = l3
                                                witness[3] = i; witness[4] = j; witness[5] = k; witness[6] = l
                                        ii += 1
    return found[0] != 0


def weight7_witness_3x4(H, p, block=8, i_max=None, log=None, method="index", i_min=0):
    """Weight-7 witness by a 3+4 split: normalised left-3 table, thread-parallel right-4 scan with
    all (p-1)^4 patterns in blocks of leading columns (early exit).  Returns 7 columns or None
    (None = no weight-7 word with leading right column in [i_min, i_max)).  Assumes no weight < 7.
    ``i_min`` resumes a scan whose blocks below it were already done (multiple of ``block``).
    ``method``: "index" (bucket-indexed scan, default) or "searchsorted" (original kernel)."""
    import time as _time

    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if n < 7:
        return None
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left3_norm(H, p, powers)
    if fast:
        bstart, shift = _left_index(lcodes)
    found = np.zeros(1, dtype=np.int64)
    witness = np.full(7, -1, dtype=np.int32)
    i_max = n if i_max is None else int(i_max)
    for i_lo in range(int(i_min), i_max, block):
        t0 = _time.time()
        if fast:
            hit = _scan_right4_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness,
                                   i_lo, min(i_lo + block, i_max))
        else:
            hit = _scan_right4_full(H, p, powers, lcodes, lsupp, i_lo, min(i_lo + block, i_max), found, witness)
        if log is not None:
            log(i_lo, min(i_lo + block, i_max), _time.time() - t0)
        if hit:
            return [int(c) for c in witness]
    return None


def weight6_witness_3x3(H, p, method="index"):
    """Weight-6 witness by a 3+3 split: normalised left-3 table (C(n,3)(p-1)^2 entries, 20 B each)
    and a thread-parallel right-3 scan with all (p-1)^3 patterns.  Far fewer probes than the 2+4
    split (C(n,3)(p-1)^3 vs C(n,4)(p-1)^3) when the table fits (n ~ 400 at p = 7: ~8 GB).
    Returns the 6 columns or None.  Assumes no weight < 6.  ``method``: "index" (bucket-indexed
    scan, default) or "searchsorted" (original kernel)."""
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if n < 6:
        return None
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left3_norm(H, p, powers)
    found = np.zeros(1, dtype=np.int64)
    witness = np.full(6, -1, dtype=np.int32)
    if fast:
        bstart, shift = _left_index(lcodes)
        hit = _scan_right3_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness, 0, n)
    else:
        hit = _scan_right3_full(H, p, powers, lcodes, lsupp, found, witness)
    if hit:
        return [int(c) for c in witness]
    return None


def weight6_exists_via_2_4(H, p, i_max=None, method="index"):
    """True iff H has 6 F_p-dependent columns, found via a 2+4 split (a=2 left table + b=4 stream).
    Memory = the a=2 left table only, so this certifies d=6 at n~2000 where the standard a=3,b=3
    d=6 path OOMs. ``i_max`` bounds the weight-4 leading column (default: all n) so a d>=7 set
    can't hang; a genuine d=6 code is found within a small budget. Assumes no weight<6 (call after
    min_dependent_columns(d_max=5) finds nothing).  ``method``: "index" (bucket-indexed,
    thread-parallel stream in blocks of 16 leading columns, default) or "searchsorted" (the
    original serial stream)."""
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if n < 6:
        return False
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left(H, p, 2, powers)
    if lcodes.shape[0] == 0:
        return False
    i_max = n if i_max is None else int(i_max)
    if not fast:
        return bool(_scan_right_b4(H, p, powers, lcodes, lsupp, i_max))
    bstart, shift = _left_index(lcodes)
    found = np.zeros(1, dtype=np.int64)
    witness = np.full(6, -1, dtype=np.int32)
    for i_lo in range(0, i_max, 16):
        if _scan_right_b4_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness,
                              i_lo, min(i_lo + 16, i_max)):
            return True
    return False


@njit(cache=True)
def _fp_dependent_b3(H, p, lcols, i, j, k, a):
    """Rank-verify: are the a+3 columns (lcols[:a] then i,j,k) F_p-dependent? Scalar-arg form of
    _fp_dependent for the parallel b=3 scan (no per-iteration array to confuse numba's parfor)."""
    r = H.shape[0]
    d = a + 3
    M = np.empty((r, d), dtype=np.int64)
    for s in range(a):
        c = lcols[s]
        for t in range(r):
            M[t, s] = H[t, c] % p
    for t in range(r):
        M[t, a] = H[t, i] % p
        M[t, a + 1] = H[t, j] % p
        M[t, a + 2] = H[t, k] % p
    rank = 0
    for col in range(d):
        piv = -1
        for row in range(rank, r):
            if M[row, col] % p != 0:
                piv = row
                break
        if piv < 0:
            continue
        if piv != rank:
            for cc in range(d):
                tmp = M[rank, cc]; M[rank, cc] = M[piv, cc]; M[piv, cc] = tmp
        inv = _inv(M[rank, col], p)
        for cc in range(d):
            M[rank, cc] = (M[rank, cc] * inv) % p
        for row in range(r):
            if row != rank and M[row, col] % p != 0:
                f = M[row, col]
                for cc in range(d):
                    val = (M[row, cc] - f * M[rank, cc]) % p
                    if val < 0:
                        val += p
                    M[row, cc] = val
        rank += 1
        if rank == r:
            break
    return rank < d


@njit(cache=True, parallel=True)
def _scan_right_b3_parallel(H, p, powers, lcodes, lsupp):
    """Thread-parallel (prange over the leading column) full b=3 stream against an a=2 left table
    -> does a weight-5 dependency exist? No early exit (a full scan is needed to PROVE none, i.e.
    d>=6), so prange gives a near-linear speedup on the expensive case. Identical verdict to the
    serial ``_scan_right`` for b=3; used to make the d>=6 proof tractable at n~2000 (~min not hr)."""
    r, n = H.shape
    N = lcodes.shape[0]
    a = lsupp.shape[1]
    total = 0
    for i in prange(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                for c2 in range(1, p):
                    for c3 in range(1, p):
                        target = np.uint64(0)
                        for t in range(r):
                            v = (H[t, i] + c2 * H[t, j] + c3 * H[t, k]) % p
                            target = target + powers[t] * np.uint64((p - v) % p)
                        ii = np.searchsorted(lcodes, target)
                        while ii < N and lcodes[ii] == target:
                            ok = True
                            for s in range(a):
                                ls = lsupp[ii, s]
                                if ls == i or ls == j or ls == k:
                                    ok = False
                                    break
                            if ok and _fp_dependent_b3(H, p, lsupp[ii], i, j, k, a):
                                total += 1
                            ii += 1
    return total > 0


def weight5_exists_parallel(H, p, method="index"):
    """True iff H has a weight-5 (a=2 + b=3) F_p-dependent column set, via the thread-parallel
    full b=3 scan. Same verdict as weight_d_exists_fast(H,p,5) but scans in parallel, so proving
    ABSENCE (the d>=6 case, no early exit) is ~cores-times faster. Call after ruling out weight<=4.
    ``method``: "index" (bucket-indexed scan, default) or "searchsorted" (original kernel)."""
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if n < 5:
        return False
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left(H, p, 2, powers)
    if lcodes.shape[0] == 0:
        return False
    if fast:
        bstart, shift = _left_index(lcodes)
        return bool(_scan_right_b3_idx(H, p, powers, lcodes, lsupp, bstart, shift, 0, n) > 0)
    return bool(_scan_right_b3_parallel(H, p, powers, lcodes, lsupp))


def distance_is_ge6_parallel(H, p):
    """True iff min distance >= 6 (no weight<=5), using fast serial checks for d<=4 and the
    thread-parallel b=3 scan for weight-5. The tractable d>=6 PROOF at n~2000."""
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if r == 0 or (H == 0).all(axis=0).any():
        return False
    for d in (2, 3, 4):
        if weight_d_exists_fast(H, p, d):
            return False
    return not weight5_exists_parallel(H, p)


def min_distance_upto6_lowmem(H, p):
    """Exact min distance as an int in 1..6, or 7 meaning ">=7", using ONLY a<=2 left tables.

    d=1..5 go through the standard MITM halves (a<=2, memory-safe); d=6 uses the 2+4 split
    (a=2 left table + b=4 stream) instead of the a=3,b=3 path whose C(n,3)(p-1)^3 left table is
    ~TBs at n~2000. So this certifies d=6 codes on a normal RAM budget where min_dependent_columns
    OOMs -- the enabler for the gamma<1 (d>=6) regime. Returning 7 requires the full b=4 scan
    (feasible only at small n); at large n a d>=7 code makes the b=4 stream infeasible (expected)."""
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if r == 0:
        return 1
    if (H == 0).all(axis=0).any():
        return 1
    for d in (2, 3, 4, 5):
        if weight_d_exists_fast(H, p, d):
            return d
    if weight6_exists_via_2_4(H, p):
        return 6
    return 7


def weight_d_exists_fast(H, p, d, method="index"):
    """True iff H has d columns with a nontrivial zero F_p-combination using all d (assumes no
    weight < d exists -- call with increasing d). Numba MITM; identical result to the numpy path.
    ``method``: "index" (bucket-indexed right scan for the b = 3 splits d = 5, 6; default) or
    "searchsorted" (original per-probe binary search).  d <= 4 always uses the original kernel
    (tiny tables)."""
    fast = _check_method(method)
    if d < 2 or d > 6:
        # the halves are a <= 3 / b <= 3 only; a larger d would silently scan the wrong weight
        raise ValueError(f"weight_d_exists_fast certifies 2 <= d <= 6 only (got d={d}); "
                         "use weight7_witness_3x4 for d = 7")
    H = np.ascontiguousarray(np.asarray(H, dtype=np.int64) % p)
    r, n = H.shape
    if d > n:
        return False
    a, b = d // 2, d - d // 2
    powers = _powers_u64(p, r)
    lcodes, lsupp = _build_left(H, p, a, powers)
    if lcodes.shape[0] == 0:
        return False
    if fast and b == 3:
        bstart, shift = _left_index(lcodes)
        return bool(_scan_right3_norm_idx(H, p, powers, lcodes, lsupp, bstart, shift))
    return bool(_scan_right(H, p, b, powers, lcodes, lsupp))


# ----------------------------------------------------------------------------------------------
# Bucket-indexed right-hand scans: a cache-friendly join against the sorted left table
# ----------------------------------------------------------------------------------------------
#
# The scans above look every right-hand target up with np.searchsorted in a table of 1e7-4e8
# codes: a ~log2(N)-deep binary search whose lower ~half of the levels are all cache misses, and
# a dependent chain, so the core cannot overlap consecutive probes.  On top of that each probe
# recomputes the hash with two 64-bit divisions per row.  Measured: ~1e5-1e6 probes/s/thread.
#
# The ``_idx`` kernels keep the SAME probe sequence, the same hash, the same table and the same
# exact verification, and change only the lookup and the arithmetic:
#   * ``_left_index`` builds, once per table, ``bstart[beta]`` = first table position whose top
#     K hash bits are >= beta.  A probe reads bstart[beta], bstart[beta+1] and the ~8-16 codes
#     between them (one or two adjacent cache lines).  Consecutive probes are independent, so
#     the out-of-order core overlaps their misses (memory-level parallelism) instead of
#     serialising ~12 misses per probe.  Index memory ~N bytes (<= 5% of the table).
#   * ``_scaled_cols`` tabulates (c * H[t, j]) % p once; the right-hand sums are then reduced by
#     table lookups (``red``/``neg`` over [0, 2p)) -- no division in the hot loop.  Partial sums
#     over the leading columns are reused across the innermost column (``U2``/``U3``).
# Correctness of a hit is still decided by the exact F_p test, so a bucket is only a filter.
# Every public function keeps a ``method="searchsorted"`` switch to the original kernels.

@njit(cache=True)
def _left_index(lcodes):
    """Bucket index over an ASCENDING uint64 code table: ``bstart[beta]`` = first position whose
    code has top-K bits >= beta, for beta in [0, 2^K], bstart[2^K] = N.  K is the largest value
    with 2^K <= N / 8 (K <= 30), i.e. ~8-16 codes per bucket and <= N bytes of index.  Returns
    (bstart int64[2^K + 1], shift = 64 - K)."""
    N = lcodes.shape[0]
    K = 1
    while K < 30 and (np.int64(1) << np.int64(K + 3)) <= N:
        K += 1
    sh = np.uint64(64 - K)
    nb = np.int64(1) << np.int64(K)
    bstart = np.empty(nb + 1, dtype=np.int64)
    ii = 0
    for beta in range(nb):
        b = np.uint64(beta)
        while ii < N and (lcodes[ii] >> sh) < b:
            ii += 1
        bstart[beta] = ii
    bstart[nb] = N
    return bstart, np.int64(64 - K)


@njit(cache=True)
def _scaled_cols(H, p):
    """CHT[j, c, t] = (c * H[t, j]) % p (int64, c in [0, p)): the right-hand hash loops add
    pre-reduced scaled columns and reduce by table lookup instead of dividing per row."""
    r, n = H.shape
    CHT = np.empty((n, p, r), dtype=np.int64)
    for j in range(n):
        for c in range(p):
            for t in range(r):
                CHT[j, c, t] = (c * H[t, j]) % p
    return CHT


@njit(cache=True)
def _mod_tables(p):
    """red[s] = s % p and neg[s] = (-s) % p for s in [0, 2p) (a sum of two reduced residues)."""
    red = np.empty(2 * p, dtype=np.int64)
    neg = np.empty(2 * p, dtype=np.int64)
    for s in range(2 * p):
        red[s] = s % p
        neg[s] = (p - s % p) % p
    return red, neg


_BATCH = 1024                           # right-hand targets staged per innermost column


@njit(cache=True)
def _batch_step(q1):
    """Rows of the partial-sum table per staged batch so that a batch holds ~_BATCH targets."""
    s = _BATCH // q1
    return s if s >= 1 else 1


# Each kernel below stages the probes of one innermost column in two passes over a batch of
# <= ~_BATCH coefficient patterns: pass 1 computes the targets and reads the two index entries
# (independent loads, so the core overlaps their cache misses); pass 2 walks the matching
# buckets (sorted, early exit past the target) and verifies hits exactly.  The probe SET and the
# hit handling are those of the original kernels; only the memory access schedule changes.

@njit(cache=True)
def _stage_b3(powers, neg, U, CHT, k, q0, q_cnt, q1, bstart, sh, tb, lo, hi):
    """Pass 1 for a b=3 right side: targets of the patterns (U row q0 + q // q1, last coeff
    q % q1 + 1) for q in [0, q_cnt * q1) into tb, bucket bounds into lo/hi."""
    r = U.shape[1]
    b = 0
    for qq in range(q_cnt):
        q = q0 + qq
        for c3 in range(1, q1 + 1):
            target = np.uint64(0)
            for t in range(r):
                target = target + powers[t] * np.uint64(neg[U[q, t] + CHT[k, c3, t]])
            beta = np.int64(target >> sh)
            tb[b] = target
            lo[b] = bstart[beta]
            hi[b] = bstart[beta + 1]
            b += 1
    return b


@njit(cache=True)
def _scan_right3_norm_idx(H, p, powers, lcodes, lsupp, bstart, shift):
    """Serial, early-exit b=3 right stream (first coefficient 1) against an a-column left table
    (a = lsupp.shape[1]) through the bucket index: same verdict as ``_scan_right(..., 3, ...)``
    (the d = 5 and d = 6 paths of ``weight_d_exists_fast``)."""
    r, n = H.shape
    a = lsupp.shape[1]
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    rcols = np.empty(3, dtype=np.int32)
    U = np.empty((p, r), dtype=np.int64)
    tb = np.empty(q1 * q1, dtype=np.uint64)
    lo = np.empty(q1 * q1, dtype=np.int64)
    hi = np.empty(q1 * q1, dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            for c2 in range(1, p):
                for t in range(r):
                    U[c2, t] = red[CHT[i, 1, t] + CHT[j, c2, t]]
            for k in range(j + 1, n):
                nb = _stage_b3(powers, neg, U, CHT, k, 1, q1, q1, bstart, sh, tb, lo, hi)
                for b in range(nb):
                    target = tb[b]
                    ii = lo[b]
                    end = hi[b]
                    while ii < end:
                        c = lcodes[ii]
                        if c == target:
                            disjoint = True
                            for s in range(a):
                                ls = lsupp[ii, s]
                                if ls == i or ls == j or ls == k:
                                    disjoint = False
                                    break
                            if disjoint:
                                rcols[0] = i; rcols[1] = j; rcols[2] = k
                                if _fp_dependent(H, p, lsupp[ii], rcols, a, 3):
                                    return True
                        elif c > target:
                            break
                        ii += 1
    return False


@njit(cache=True, parallel=True)
def _scan_right_b3_idx(H, p, powers, lcodes, lsupp, bstart, shift, i_lo, i_hi):
    """Indexed ``_scan_right_b3_parallel`` restricted to leading columns [i_lo, i_hi): full
    (no early exit) b=3 stream with the first coefficient 1 against an a=2 (or a=3) left table.
    Returns the number of rank-verified hits (> 0 iff a weight-(a+3) dependency exists)."""
    r, n = H.shape
    a = lsupp.shape[1]
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    total = 0
    for i in prange(i_lo, min(i_hi, n)):
        U = np.empty((p, r), dtype=np.int64)
        tb = np.empty(q1 * q1, dtype=np.uint64)
        lo = np.empty(q1 * q1, dtype=np.int64)
        hi = np.empty(q1 * q1, dtype=np.int64)
        for j in range(i + 1, n):
            for c2 in range(1, p):
                for t in range(r):
                    U[c2, t] = red[CHT[i, 1, t] + CHT[j, c2, t]]
            for k in range(j + 1, n):
                nb = _stage_b3(powers, neg, U, CHT, k, 1, q1, q1, bstart, sh, tb, lo, hi)
                for b in range(nb):
                    target = tb[b]
                    ii = lo[b]
                    end = hi[b]
                    while ii < end:
                        c = lcodes[ii]
                        if c == target:
                            ok = True
                            for s in range(a):
                                ls = lsupp[ii, s]
                                if ls == i or ls == j or ls == k:
                                    ok = False
                                    break
                            if ok and _fp_dependent_b3(H, p, lsupp[ii], i, j, k, a):
                                total += 1
                        elif c > target:
                            break
                        ii += 1
    return total


@njit(cache=True, parallel=True)
def _census_weight5_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift, i_lo, i_hi):
    """Indexed ``_census_weight5_per_output`` restricted to leading columns [i_lo, i_hi)."""
    r, n = H.shape
    k = H1.shape[0]
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(i_lo, min(i_hi, n)):
        U = np.empty((p, r), dtype=np.int64)
        tb = np.empty(q1 * q1, dtype=np.uint64)
        lo = np.empty(q1 * q1, dtype=np.int64)
        hi = np.empty(q1 * q1, dtype=np.int64)
        for j in range(i + 1, n):
            for c2 in range(1, p):
                for t in range(r):
                    U[c2, t] = red[CHT[i, 1, t] + CHT[j, c2, t]]
            for kk in range(j + 1, n):
                nb = _stage_b3(powers, neg, U, CHT, kk, 1, q1, q1, bstart, sh, tb, lo, hi)
                for b in range(nb):
                    target = tb[b]
                    ii = lo[b]
                    end = hi[b]
                    while ii < end:
                        c = lcodes[ii]
                        if c == target:
                            l1 = lsupp[ii, 0]
                            l2 = lsupp[ii, 1]
                            if (l1 != i and l1 != j and l1 != kk and l2 != i and l2 != j
                                    and l2 != kk):
                                c2 = b // q1 + 1
                                c3 = b % q1 + 1
                                a1 = lcoef[ii, 0]
                                a2 = lcoef[ii, 1]
                                ok = True
                                for t in range(r):
                                    if (a1 * H[t, l1] + a2 * H[t, l2] + H[t, i] + c2 * H[t, j]
                                            + c3 * H[t, kk]) % p != 0:
                                        ok = False
                                        break
                                if ok:
                                    found[i] += 1
                                    for o in range(k):
                                        if (a1 * H1[o, l1] + a2 * H1[o, l2] + H1[o, i]
                                                + c2 * H1[o, j] + c3 * H1[o, kk]) % p != 0:
                                            fails[i, o] += 1
                        elif c > target:
                            break
                        ii += 1
    return fails, found


@njit(cache=True, parallel=True)
def _scan_right3_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness, i_lo, i_hi):
    """Indexed ``_scan_right3_full`` (3+3 witness, all (p-1)^3 right patterns against the
    normalised left-3 table) restricted to leading columns [i_lo, i_hi); shared stop flag."""
    r, n = H.shape
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    step = _batch_step(q1)
    for i in prange(i_lo, min(i_hi, n)):
        rcols = np.empty(3, dtype=np.int32)
        U = np.empty((q1 * q1, r), dtype=np.int64)
        tb = np.empty(step * q1, dtype=np.uint64)
        lo = np.empty(step * q1, dtype=np.int64)
        hi = np.empty(step * q1, dtype=np.int64)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for c1 in range(1, p):
                for c2 in range(1, p):
                    q = (c1 - 1) * q1 + (c2 - 1)
                    for t in range(r):
                        U[q, t] = red[CHT[i, c1, t] + CHT[j, c2, t]]
            for k in range(j + 1, n):
                for q0 in range(0, q1 * q1, step):
                    qc = min(step, q1 * q1 - q0)
                    nb = _stage_b3(powers, neg, U, CHT, k, q0, qc, q1, bstart, sh, tb, lo, hi)
                    for b in range(nb):
                        target = tb[b]
                        ii = lo[b]
                        end = hi[b]
                        while ii < end:
                            c = lcodes[ii]
                            if c == target:
                                l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                if (l1 != i and l1 != j and l1 != k and l2 != i and l2 != j
                                        and l2 != k and l3 != i and l3 != j and l3 != k):
                                    rcols[0] = i; rcols[1] = j; rcols[2] = k
                                    if _fp_dependent(H, p, lsupp[ii], rcols, 3, 3):
                                        found[0] = 1
                                        witness[0] = l1; witness[1] = l2; witness[2] = l3
                                        witness[3] = i; witness[4] = j; witness[5] = k
                            elif c > target:
                                break
                            ii += 1
    return found[0] != 0


@njit(cache=True, parallel=True)
def _census_weight6_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift, i_lo, i_hi):
    """Indexed ``_census_weight6_3x3`` restricted to leading columns [i_lo, i_hi)."""
    r, n = H.shape
    k = H1.shape[0]
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    step = _batch_step(q1)
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(i_lo, min(i_hi, n)):
        U = np.empty((q1 * q1, r), dtype=np.int64)
        tb = np.empty(step * q1, dtype=np.uint64)
        lo = np.empty(step * q1, dtype=np.int64)
        hi = np.empty(step * q1, dtype=np.int64)
        for j in range(i + 1, n):
            for c1 in range(1, p):
                for c2 in range(1, p):
                    q = (c1 - 1) * q1 + (c2 - 1)
                    for t in range(r):
                        U[q, t] = red[CHT[i, c1, t] + CHT[j, c2, t]]
            for kk in range(j + 1, n):
                for q0 in range(0, q1 * q1, step):
                    qc = min(step, q1 * q1 - q0)
                    nb = _stage_b3(powers, neg, U, CHT, kk, q0, qc, q1, bstart, sh, tb, lo, hi)
                    for b in range(nb):
                        target = tb[b]
                        ii = lo[b]
                        end = hi[b]
                        while ii < end:
                            c = lcodes[ii]
                            if c == target:
                                l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                if (l1 != i and l1 != j and l1 != kk and l2 != i and l2 != j
                                        and l2 != kk and l3 != i and l3 != j and l3 != kk):
                                    q = q0 + b // q1
                                    c1 = q // q1 + 1
                                    c2 = q % q1 + 1
                                    c3 = b % q1 + 1
                                    a2 = lcoef[ii, 0]; a3 = lcoef[ii, 1]
                                    ok = True
                                    for t in range(r):
                                        if (H[t, l1] + a2 * H[t, l2] + a3 * H[t, l3] + c1 * H[t, i]
                                                + c2 * H[t, j] + c3 * H[t, kk]) % p != 0:
                                            ok = False
                                            break
                                    if ok:
                                        found[i] += 1
                                        for o in range(k):
                                            if (H1[o, l1] + a2 * H1[o, l2] + a3 * H1[o, l3]
                                                    + c1 * H1[o, i] + c2 * H1[o, j]
                                                    + c3 * H1[o, kk]) % p != 0:
                                                fails[i, o] += 1
                            elif c > target:
                                break
                            ii += 1
    return fails, found


@njit(cache=True, parallel=True)
def _scan_right4_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness, i_lo, i_hi):
    """Indexed ``_scan_right4_full`` (3+4 witness, all (p-1)^4 right patterns against the
    normalised left-3 table) over leading columns [i_lo, i_hi); shared stop flag."""
    r, n = H.shape
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    Q3 = q1 * q1 * q1
    step = _batch_step(q1)
    for i in prange(i_lo, min(i_hi, n)):
        rcols = np.empty(4, dtype=np.int32)
        U2 = np.empty((q1 * q1, r), dtype=np.int64)
        U3 = np.empty((Q3, r), dtype=np.int64)
        tb = np.empty(step * q1, dtype=np.uint64)
        lo = np.empty(step * q1, dtype=np.int64)
        hi = np.empty(step * q1, dtype=np.int64)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for c1 in range(1, p):
                for c2 in range(1, p):
                    q = (c1 - 1) * q1 + (c2 - 1)
                    for t in range(r):
                        U2[q, t] = red[CHT[i, c1, t] + CHT[j, c2, t]]
            for k in range(j + 1, n):
                for q in range(q1 * q1):
                    for c3 in range(1, p):
                        q3 = q * q1 + (c3 - 1)
                        for t in range(r):
                            U3[q3, t] = red[U2[q, t] + CHT[k, c3, t]]
                for l in range(k + 1, n):
                    for q0 in range(0, Q3, step):
                        qc = min(step, Q3 - q0)
                        nb = _stage_b3(powers, neg, U3, CHT, l, q0, qc, q1, bstart, sh, tb, lo, hi)
                        for b in range(nb):
                            target = tb[b]
                            ii = lo[b]
                            end = hi[b]
                            while ii < end:
                                c = lcodes[ii]
                                if c == target:
                                    l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                    if (l1 != i and l1 != j and l1 != k and l1 != l and l2 != i and l2 != j
                                            and l2 != k and l2 != l and l3 != i and l3 != j and l3 != k and l3 != l):
                                        rcols[0] = i; rcols[1] = j; rcols[2] = k; rcols[3] = l
                                        if _fp_dependent(H, p, lsupp[ii], rcols, 3, 4):
                                            found[0] = 1
                                            witness[0] = l1; witness[1] = l2; witness[2] = l3
                                            witness[3] = i; witness[4] = j; witness[5] = k; witness[6] = l
                                elif c > target:
                                    break
                                ii += 1
    return found[0] != 0


@njit(cache=True, parallel=True)
def _census_weight7_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift, i_lo, i_hi):
    """Indexed ``_census_weight7_3x4`` over leading columns [i_lo, i_hi)."""
    r, n = H.shape
    k = H1.shape[0]
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    Q3 = q1 * q1 * q1
    step = _batch_step(q1)
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(i_lo, min(i_hi, n)):
        U2 = np.empty((q1 * q1, r), dtype=np.int64)
        U3 = np.empty((Q3, r), dtype=np.int64)
        tb = np.empty(step * q1, dtype=np.uint64)
        lo = np.empty(step * q1, dtype=np.int64)
        hi = np.empty(step * q1, dtype=np.int64)
        for j in range(i + 1, n):
            for c1 in range(1, p):
                for c2 in range(1, p):
                    q = (c1 - 1) * q1 + (c2 - 1)
                    for t in range(r):
                        U2[q, t] = red[CHT[i, c1, t] + CHT[j, c2, t]]
            for kk in range(j + 1, n):
                for q in range(q1 * q1):
                    for c3 in range(1, p):
                        q3 = q * q1 + (c3 - 1)
                        for t in range(r):
                            U3[q3, t] = red[U2[q, t] + CHT[kk, c3, t]]
                for ll in range(kk + 1, n):
                    for q0 in range(0, Q3, step):
                        qc = min(step, Q3 - q0)
                        nb = _stage_b3(powers, neg, U3, CHT, ll, q0, qc, q1, bstart, sh, tb, lo, hi)
                        for b in range(nb):
                            target = tb[b]
                            ii = lo[b]
                            end = hi[b]
                            while ii < end:
                                c = lcodes[ii]
                                if c == target:
                                    l1 = lsupp[ii, 0]; l2 = lsupp[ii, 1]; l3 = lsupp[ii, 2]
                                    if (l1 != i and l1 != j and l1 != kk and l1 != ll and l2 != i and l2 != j
                                            and l2 != kk and l2 != ll and l3 != i and l3 != j and l3 != kk and l3 != ll):
                                        q3 = q0 + b // q1
                                        c1 = q3 // (q1 * q1) + 1
                                        c2 = (q3 // q1) % q1 + 1
                                        c3 = q3 % q1 + 1
                                        c4 = b % q1 + 1
                                        a2 = lcoef[ii, 0]; a3 = lcoef[ii, 1]
                                        ok = True
                                        for t in range(r):
                                            if (H[t, l1] + a2 * H[t, l2] + a3 * H[t, l3] + c1 * H[t, i]
                                                    + c2 * H[t, j] + c3 * H[t, kk] + c4 * H[t, ll]) % p != 0:
                                                ok = False
                                                break
                                        if ok:
                                            found[i] += 1
                                            for o in range(k):
                                                if (H1[o, l1] + a2 * H1[o, l2] + a3 * H1[o, l3]
                                                        + c1 * H1[o, i] + c2 * H1[o, j]
                                                        + c3 * H1[o, kk] + c4 * H1[o, ll]) % p != 0:
                                                    fails[i, o] += 1
                                elif c > target:
                                    break
                                ii += 1
    return fails, found


@njit(cache=True, parallel=True)
def _scan_right_b4_idx(H, p, powers, lcodes, lsupp, bstart, shift, found, witness, i_lo, i_hi):
    """Indexed ``_scan_right_b4_parallel`` (2+4 witness: b=4 stream with the first coefficient 1
    against the a=2 left table) over leading columns [i_lo, i_hi); shared stop flag."""
    r, n = H.shape
    CHT = _scaled_cols(H, p)
    red, neg = _mod_tables(p)
    sh = np.uint64(shift)
    q1 = p - 1
    Q2 = q1 * q1
    step = _batch_step(q1)
    for i in prange(i_lo, min(i_hi, n)):
        rcols = np.empty(4, dtype=np.int32)
        U2 = np.empty((p, r), dtype=np.int64)
        U3 = np.empty((Q2, r), dtype=np.int64)
        tb = np.empty(step * q1, dtype=np.uint64)
        lo = np.empty(step * q1, dtype=np.int64)
        hi = np.empty(step * q1, dtype=np.int64)
        for j in range(i + 1, n):
            if found[0] != 0:
                break
            for c2 in range(1, p):
                for t in range(r):
                    U2[c2, t] = red[CHT[i, 1, t] + CHT[j, c2, t]]
            for k in range(j + 1, n):
                for c2 in range(1, p):
                    for c3 in range(1, p):
                        q = (c2 - 1) * q1 + (c3 - 1)
                        for t in range(r):
                            U3[q, t] = red[U2[c2, t] + CHT[k, c3, t]]
                for l in range(k + 1, n):
                    for q0 in range(0, Q2, step):
                        qc = min(step, Q2 - q0)
                        nb = _stage_b3(powers, neg, U3, CHT, l, q0, qc, q1, bstart, sh, tb, lo, hi)
                        for b in range(nb):
                            target = tb[b]
                            ii = lo[b]
                            end = hi[b]
                            while ii < end:
                                c = lcodes[ii]
                                if c == target:
                                    l1 = lsupp[ii, 0]
                                    l2 = lsupp[ii, 1]
                                    if (l1 != i and l1 != j and l1 != k and l1 != l and l2 != i
                                            and l2 != j and l2 != k and l2 != l):
                                        rcols[0] = i; rcols[1] = j; rcols[2] = k; rcols[3] = l
                                        if _fp_dependent(H, p, lsupp[ii], rcols, 2, 4):
                                            found[0] = 1
                                            witness[0] = l1; witness[1] = l2; witness[2] = i
                                            witness[3] = j; witness[4] = k; witness[5] = l
                                elif c > target:
                                    break
                                ii += 1
    return found[0] != 0


_METHODS = ("index", "searchsorted")


def _check_method(method):
    if method not in _METHODS:
        raise ValueError(f"method must be one of {_METHODS}, got {method!r}")
    return method == "index"


# ----------------------------------------------------------------------------------------------
# Weight-5 census with per-output classification (leading-order surrogate at n ~ 2000)
# ----------------------------------------------------------------------------------------------

@njit(cache=True)
def _build_left2_coef(H, p, powers):
    """All 2-subsets x all nonzero coefficient pairs, WITH the coefficients kept, sorted by hash:
    (codes uint64[N], supp int32[N,2], coef int8[N,2])."""
    r, n = H.shape
    N = (n * (n - 1) // 2) * (p - 1) * (p - 1)
    codes = np.empty(N, dtype=np.uint64)
    supp = np.empty((N, 2), dtype=np.int32)
    coef = np.empty((N, 2), dtype=np.int8)
    idx = 0
    for l1 in range(n):
        for l2 in range(l1 + 1, n):
            for a1 in range(1, p):
                for a2 in range(1, p):
                    h = np.uint64(0)
                    for t in range(r):
                        v = (a1 * H[t, l1] + a2 * H[t, l2]) % p
                        h = h + powers[t] * np.uint64(v)
                    codes[idx] = h
                    supp[idx, 0] = l1
                    supp[idx, 1] = l2
                    coef[idx, 0] = a1
                    coef[idx, 1] = a2
                    idx += 1
    order = np.argsort(codes)
    return codes[order], supp[order], coef[order]


@njit(cache=True, parallel=True)
def _census_weight5_per_output(H, H1, p, powers, lcodes, lsupp, lcoef):
    """Full 2+3 scan; every hash hit is verified EXACTLY (the stored left pair + coefficients
    together with (i, j, kk; 1, c2, c3) must sum to zero), then classified against the logical
    rows H1.  Returns (fails int64[n, k] by leading right column, found int64[n]).  Each scalar
    class of a weight-5 vector is found exactly once per 3-subset of its support, i.e. 10 times
    (the coefficient of the smallest right column is normalised to 1), when no weight <= 4
    dependency exists."""
    r, n = H.shape
    k = H1.shape[0]
    N = lcodes.shape[0]
    fails = np.zeros((n, k), dtype=np.int64)
    found = np.zeros(n, dtype=np.int64)
    for i in prange(n):
        for j in range(i + 1, n):
            for kk in range(j + 1, n):
                for c2 in range(1, p):
                    for c3 in range(1, p):
                        target = np.uint64(0)
                        for t in range(r):
                            v = (H[t, i] + c2 * H[t, j] + c3 * H[t, kk]) % p
                            target = target + powers[t] * np.uint64((p - v) % p)
                        ii = np.searchsorted(lcodes, target)
                        while ii < N and lcodes[ii] == target:
                            l1 = lsupp[ii, 0]
                            l2 = lsupp[ii, 1]
                            if (l1 != i and l1 != j and l1 != kk and l2 != i and l2 != j
                                    and l2 != kk):
                                a1 = lcoef[ii, 0]
                                a2 = lcoef[ii, 1]
                                ok = True
                                for t in range(r):
                                    if (a1 * H[t, l1] + a2 * H[t, l2] + H[t, i] + c2 * H[t, j]
                                            + c3 * H[t, kk]) % p != 0:
                                        ok = False
                                        break
                                if ok:
                                    found[i] += 1
                                    for o in range(k):
                                        if (a1 * H1[o, l1] + a2 * H1[o, l2] + H1[o, i]
                                                + c2 * H1[o, j] + c3 * H1[o, kk]) % p != 0:
                                            fails[i, o] += 1
                            ii += 1
    return fails, found


def count_weight5_per_output(G0, H1, p, method="index"):
    """Per-output census of the weight-5 vectors of ker(G0) (the accepted weight-5 errors of a
    d = 5 code): returns (L_d, n_classes, fails) where ``fails[o]`` is the number of weight-5
    vectors e with h_o . e != 0, ``L_d = mean_o fails[o]`` is the per-output leading-order count
    used by ``objective.LeadingOrderCurve`` and ``n_classes`` the number of scalar classes
    (A_5 = (p-1) n_classes).  Requires d(G0) >= 5 (no weight <= 4 dependency), which makes every
    class appear exactly 10 times in the 2+3 scan; that divisibility is asserted.  Thread-parallel
    (NUMBA_NUM_THREADS); the left table is C(n,2)(p-1)^2 entries (~2 GB at n ~ 2100, p = 7).
    ``method``: "index" (bucket-indexed scan, default) or "searchsorted" (original kernel)."""
    fast = _check_method(method)
    H = np.ascontiguousarray(np.asarray(G0, dtype=np.int64) % p)
    H1 = np.ascontiguousarray(np.asarray(H1, dtype=np.int64) % p)
    r, n = H.shape
    powers = _powers_u64(p, r)
    lcodes, lsupp, lcoef = _build_left2_coef(H, p, powers)
    if fast:
        bstart, shift = _left_index(lcodes)
        fails, found = _census_weight5_idx(H, H1, p, powers, lcodes, lsupp, lcoef, bstart, shift, 0, n)
    else:
        fails, found = _census_weight5_per_output(H, H1, p, powers, lcodes, lsupp, lcoef)
    total = int(found.sum())
    per_output = fails.sum(axis=0)
    assert total % 10 == 0 and (per_output % 10 == 0).all(), \
        "weight-5 hits not in groups of 10: a weight <= 4 dependency exists (d < 5)"
    per_output = per_output // 10 * (p - 1)
    return float(per_output.mean()), total // 10, per_output
