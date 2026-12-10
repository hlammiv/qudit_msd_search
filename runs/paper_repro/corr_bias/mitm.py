"""Exhaustive meet-in-the-middle list of the accepted weight-w vectors of ker(G0) over F_p, up to scaling.

A vector e (first nonzero coefficient normalised to 1) is split into its lowest t1 = w//2 positions (left,
pattern PL, first coefficient 1) and its highest t2 = w - t1 positions (right = lam * PR, PR first coefficient 1).
Left syndromes are stored in a sorted table; every right (combination, pattern, lam) looks up -lam * S_R and keeps
left entries whose largest position is below the smallest right position.  Each class is found exactly once.
  full  : PL, PR range over all nonzero coefficients, lam over F_p^*      (all accepted weight-w classes)
  pm1   : PL, PR in {+-1} (first 1), lam in {+1,-1}                         (classes with coefficients +-1 up to scale)
  equal : PL, PR all ones, lam = 1                                         (all nonzero coefficients equal)
Syndrome codes are base-p integers (wrapping mod 2^64 when p^rows is larger; every hit is re-verified)."""
import itertools, numpy as np
from numba import njit, prange

def combos(n, t):
    return np.array(list(itertools.combinations(range(n), t)), dtype=np.int32).reshape(-1, t)

def patterns(p, t, mode, first_free=False):
    if mode == "full": vals = list(range(1, p))
    elif mode == "pm1": vals = [1, p - 1]
    else: vals = [1]
    heads = vals if first_free else [1]
    return np.array([(h,) + c for h in heads for c in itertools.product(vals, repeat=t - 1)], dtype=np.int64).reshape(-1, t)

@njit(cache=True)
def _left_codes(H, p, pw, L, PL):
    r = H.shape[0]; nL, t = L.shape; nP = PL.shape[0]
    codes = np.empty(nL * nP, dtype=np.int64); s = np.empty(r, dtype=np.int64)
    for a in range(nL):
        for b in range(nP):
            for i in range(r):
                acc = 0
                for j in range(t): acc += PL[b, j] * H[i, L[a, j]]
                s[i] = acc % p
            c = 0
            for i in range(r): c += s[i] * pw[i]
            codes[a * nP + b] = c
    return codes

@njit(cache=True)
def _search(codes, x):
    lo, hi = 0, codes.size
    while lo < hi:
        m = (lo + hi) >> 1
        if codes[m] < x: lo = m + 1
        else: hi = m
    return lo

@njit(cache=True)
def _scan(H, p, pw, n, t2, PR, LAM, codes, ids, lmax, nPL, out, cnt, first_lo, first_hi):
    r = H.shape[0]; nP = PR.shape[0]
    for f in range(first_lo, first_hi):            # smallest right position
        idx = np.empty(t2, dtype=np.int64); s = np.empty(r, dtype=np.int64)
        idx[0] = f
        for j in range(1, t2): idx[j] = f + j
        if idx[t2 - 1] >= n: continue
        while True:
            for b in range(nP):
                for i in range(r):
                    acc = 0
                    for j in range(t2): acc += PR[b, j] * H[i, idx[j]]
                    s[i] = acc % p
                for l in range(LAM.size):
                    c = 0
                    for i in range(r): c += ((p - LAM[l]) * s[i] % p) * pw[i]
                    k = _search(codes, c)
                    while k < codes.size and codes[k] == c:
                        if lmax[ids[k] // nPL] < f:
                            m = cnt[0]; cnt[0] += 1          # 
                            if m < out.shape[0]:
                                out[m, 0] = ids[k]; out[m, 1] = b; out[m, 2] = LAM[l]
                                for j in range(t2): out[m, 3 + j] = idx[j]
                        k += 1
            # next combination with idx[0] fixed
            j = t2 - 1
            while j >= 1 and idx[j] == n - t2 + j: j -= 1
            if j == 0: break
            idx[j] += 1
            for jj in range(j + 1, t2): idx[jj] = idx[jj - 1] + 1

def mitm(G0, p, w, mode="full", cap=5_000_000, log=None, f_range=None):
    """Return list of (support tuple, coefficient tuple) for every class of accepted weight-w vectors."""
    H = np.ascontiguousarray(np.asarray(G0, dtype=np.int64) % p); r, n = H.shape
    # exact base-p code if it fits, else a wrapping (mod 2^64) hash; false matches are filtered below
    pw = np.array([((p ** i) % 2 ** 64) - (2 ** 64 if (p ** i) % 2 ** 64 >= 2 ** 63 else 0) for i in range(r)], dtype=np.int64)
    t1 = w // 2; t2 = w - t1
    L = combos(n, t1); PL = patterns(p, t1, mode); PR = patterns(p, t2, mode)
    LAM = np.array(list(range(1, p)) if mode == "full" else ([1, p - 1] if mode == "pm1" else [1]), dtype=np.int64)
    codes = _left_codes(H, p, pw, L, PL); ids = np.argsort(codes, kind="stable"); codes = codes[ids]
    lmax = L[:, -1].astype(np.int64)
    if log: log(f"w={w} mode={mode}: {codes.size} left entries, right {len(PR)} patterns x {len(LAM)} scalars")
    out = np.zeros((cap, 3 + t2), dtype=np.int64); cnt = np.zeros(1, dtype=np.int64)
    _scan(H, p, pw, n, t2, PR, LAM, codes, ids.astype(np.int64), lmax, PL.shape[0], out, cnt, *(f_range or (t1, n - t2 + 1)))
    m = min(int(cnt[0]), cap); assert int(cnt[0]) < cap, "capacity"
    res = set()
    for row in out[:m]:
        if row[2] == 0: continue
        a, b = divmod(int(row[0]), PL.shape[0])
        supp = tuple(int(x) for x in L[a]) + tuple(int(x) for x in row[3:3 + t2])
        coef = tuple(int(x) for x in PL[b]) + tuple(int(row[2] * PR[int(row[1]), j] % p) for j in range(t2))
        res.add((supp, coef))
    out_list = []
    for supp, coef in sorted(res):                        # verify every word (drops hash false positives)
        v = np.zeros(n, dtype=np.int64); v[list(supp)] = coef
        if not ((H @ v) % p).any(): out_list.append((supp, coef))
    return out_list
