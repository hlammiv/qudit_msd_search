"""Stern style collision search for low weight words of ker(H) over F_p (any prime).
H is the parity check (rows x n). Finds words of weight <= w, up to scalar multiples.
Each trial picks a random pivot set J (size rank), splits the other columns into two halves,
takes `a` nonzeros from each half, and collides on `l` rows of the pivot part."""
import sys, json, time, argparse
import numpy as np
from numba import njit

@njit(cache=True)
def rref(M, p, inv):
    rows, n = M.shape
    piv = np.empty(rows, dtype=np.int64); r = 0
    for c in range(n):
        if r == rows: break
        s = -1
        for i in range(r, rows):
            if M[i, c] != 0: s = i; break
        if s < 0: continue
        if s != r:
            for j in range(n):
                t = M[s, j]; M[s, j] = M[r, j]; M[r, j] = t
        f = inv[M[r, c]]
        for j in range(n): M[r, j] = (M[r, j] * f) % p
        for i in range(rows):
            if i != r and M[i, c] != 0:
                g = M[i, c]
                for j in range(n): M[i, j] = (M[i, j] - g * M[r, j]) % p
        piv[r] = c; r += 1
    return piv[:r]

@njit(cache=True)
def window(v, l, p, neg):
    code = 0
    for t in range(l):
        x = v[t] % p
        if neg: x = (p - x) % p
        code = code * p + x
    return code

@njit(cache=True)
def collide(A, p, w, a, l, O1, O2, cap):
    # A: r x m reduced non pivot columns. Returns hits (cap x (2a+... )) as arrays of (i1,i2,c1,c2 | j1,j2,d1,d2) plus nnz
    r = A.shape[0]
    n1 = O1.shape[0]; n2 = O2.shape[0]
    pm1 = p - 1
    # left entries
    if a == 1:
        nl = n1 * 1
    else:
        nl = n1 * (n1 - 1) // 2 * pm1
    lcode = np.empty(nl, dtype=np.int64); lidx = np.empty((nl, 3), dtype=np.int32)
    s = np.empty(r, dtype=np.int64); cnt = 0
    for x in range(n1):
        if a == 1:
            for t in range(r): s[t] = (p - A[t, O1[x]]) % p
            lcode[cnt] = window(s, l, p, False); lidx[cnt, 0] = x; lidx[cnt, 1] = -1; lidx[cnt, 2] = 1; cnt += 1
        else:
            for y in range(x + 1, n1):
                for c in range(1, p):
                    for t in range(r): s[t] = (p - (A[t, O1[x]] + c * A[t, O1[y]]) % p) % p
                    lcode[cnt] = window(s, l, p, False); lidx[cnt, 0] = x; lidx[cnt, 1] = y; lidx[cnt, 2] = c; cnt += 1
    order = np.argsort(lcode); lcode = lcode[order]; lidx = lidx[order]
    hits = np.empty((cap, 8), dtype=np.int32); nh = 0
    sR = np.empty(r, dtype=np.int64)
    maxnz = w - 2 * a
    for x in range(n2):
        if a == 1:
            for c1 in range(1, p):
                for t in range(r): sR[t] = (p - (c1 * A[t, O2[x]]) % p) % p
                key = window(sR, l, p, True)
                lo = np.searchsorted(lcode, key)
                while lo < nl and lcode[lo] == key:
                    nz = 0
                    i = lidx[lo, 0]
                    for t in range(r):
                        v = (p - A[t, O1[i]]) % p + sR[t]
                        if v % p != 0:
                            nz += 1
                            if nz > maxnz: break
                    if nz <= maxnz and nh < cap:
                        hits[nh, 0] = lidx[lo, 0]; hits[nh, 1] = -1; hits[nh, 2] = 1; hits[nh, 3] = 0
                        hits[nh, 4] = x; hits[nh, 5] = -1; hits[nh, 6] = c1; hits[nh, 7] = 0; nh += 1
                    lo += 1
        else:
            for y in range(x + 1, n2):
                for c1 in range(1, p):
                    for c2 in range(1, p):
                        for t in range(r): sR[t] = (p - (c1 * A[t, O2[x]] + c2 * A[t, O2[y]]) % p) % p
                        key = window(sR, l, p, True)
                        lo = np.searchsorted(lcode, key)
                        while lo < nl and lcode[lo] == key:
                            i = lidx[lo, 0]; j = lidx[lo, 1]; cc = lidx[lo, 2]
                            nz = 0
                            for t in range(r):
                                v = (p - (A[t, O1[i]] + cc * A[t, O1[j]]) % p) % p + sR[t]
                                if v % p != 0:
                                    nz += 1
                                    if nz > maxnz: break
                            if nz <= maxnz and nh < cap:
                                hits[nh, 0] = i; hits[nh, 1] = j; hits[nh, 2] = cc; hits[nh, 3] = 0
                                hits[nh, 4] = x; hits[nh, 5] = y; hits[nh, 6] = c1; hits[nh, 7] = c2; nh += 1
                            lo += 1
    return hits[:nh]

def trial(H, p, w, a, l, rng, inv):
    r0, n = H.shape
    perm = rng.permutation(n)
    M = np.ascontiguousarray(H[:, perm] % p)
    piv = rref(M, p, inv); rk = len(piv)
    mask = np.ones(n, bool); mask[piv] = False
    O = np.nonzero(mask)[0]; O = rng.permutation(O)
    h = len(O) // 2; O1, O2 = np.sort(O[:h]), np.sort(O[h:2 * h])
    rows = rng.permutation(rk); A = np.ascontiguousarray(M[rows][:, :])  # random row order for the window
    # pivot column of row t is piv[rows[t]]
    hits = collide(A, p, w, a, l, O1.astype(np.int64), O2.astype(np.int64), 2_000_000)
    out = []
    for hit in hits:
        e = {}
        for (idx, cf, Oset) in ((hit[0], hit[2], O1), (hit[1], 1 if False else None, O1)):
            pass
        cols = []; vals = []
        if a == 1:
            cols = [O1[hit[0]], O2[hit[4]]]; vals = [1, hit[6]]
        else:
            cols = [O1[hit[0]], O1[hit[1]], O2[hit[4]], O2[hit[5]]]; vals = [1, hit[2], hit[6], hit[7]]
        s = np.zeros(rk, dtype=np.int64)
        for c, v in zip(cols, vals): s = (s - v * A[:, c]) % p
        for t in range(rk):
            if s[t]:
                cols.append(piv[rows[t]]); vals.append(int(s[t]))
        order = np.argsort([perm[c] for c in cols]); oc = [int(perm[cols[i]]) for i in order]; ov = [int(vals[i]) for i in order]
        f = pow(ov[0], -1, p); ov = [(x * f) % p for x in ov]
        out.append((tuple(oc), tuple(ov)))
    return out

def run(H, p, w, a, l, trials, seed, log=None, save=None, every=20):
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p): inv[x] = pow(x, -1, p)
    rng = np.random.default_rng(seed); found = {}; t0 = time.time()
    for t in range(trials):
        for cols, vals in trial(H, p, w, a, l, rng, inv): found[(cols, vals)] = 1
        if (t + 1) % every == 0 or t + 1 == trials:
            wd = {}
            for (c, v) in found: wd[len(c)] = wd.get(len(c), 0) + 1
            msg = f"trial {t+1} {time.time()-t0:.0f}s classes {len(found)} by weight {dict(sorted(wd.items()))}"
            print(msg, flush=True)
            if save: json.dump([[list(c), list(v)] for (c, v) in found], open(save, "w"))
    return found
