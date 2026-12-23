"""Randomised Stern search for the weight-7 words of the class block of a [[1746,270,7]]_7 sphere-charge draw
(p = 7, m = 4, r = 7; same block as scratchpad/census7_ckpt.py).  Each iteration: random column order, systematic
form [Q | I_21] on 21 pivot columns B, random split of the 381 others into A1, A2, random set L of ell pivot rows.
Weight-2 patterns on A1 (first coefficient 1) and A2 (all coefficients) are matched on the L rows; a match whose
full syndrome has weight 3 off L gives a weight-7 word (2 + 2 + 3).  Found classes are deduplicated (first
coefficient 1), verified, and checkpointed.  Completeness is checked against the exhaustive census (46 classes and
its per-output counts for seed 19) and by the iteration of the last new class.
usage: stern7.py SEED_DRAW ITERS OUT.json [RNGSEED] [ELL]"""
import sys, os, json, time, numpy as np
from numba import njit
from qmsd.weighted import weighted_support, quadric, class_points, weighted_code
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))  # repo root
draw, iters, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
rseed = int(sys.argv[4]) if len(sys.argv) > 4 else 1; ell = int(sys.argv[5]) if len(sys.argv) > 5 else 7
p, m, r, k = 7, 4, 7, 270
rec = json.load(open(f"{ROOT}/runs/certify/p7_k{k}_seed{draw}.json") if os.path.exists(f"{ROOT}/runs/certify/p7_k{k}_seed{draw}.json") else open(f"p7_k{k}_seed{draw}.json"))
GX, X, mu = weighted_support(p, m, quadric(p, m, (1, 1, 1, 1)), r)
cols = rec["cols_in_X"]; cset = set(class_points(mu, p, 1))
G0, H1, coeffs = weighted_code(GX, mu, cols, p)
keep = [l for l in range(GX.shape[1]) if l not in set(cols)]
C = [j for j, l in enumerate(keep) if l in cset]
Gc = np.asarray(G0, dtype=np.int64)[:, C] % p; Gc = Gc[Gc.any(axis=1)]
H1c = np.asarray(H1, dtype=np.int64)[:, C] % p
nc = Gc.shape[1]
INV = np.array([0, 1, 4, 5, 2, 3, 6], dtype=np.int64)

@njit(cache=True)
def systematic(M, p, inv):
    M = M.copy(); rows, n = M.shape; piv = np.empty(rows, dtype=np.int64); rr = 0
    for c in range(n):
        if rr == rows: break
        q = -1
        for i in range(rr, rows):
            if M[i, c] != 0: q = i; break
        if q < 0: continue
        for j in range(n): M[rr, j], M[q, j] = M[q, j], M[rr, j]
        f = inv[M[rr, c]]
        for j in range(n): M[rr, j] = M[rr, j] * f % p
        for i in range(rows):
            if i != rr and M[i, c] != 0:
                g = M[i, c]
                for j in range(n): M[i, j] = (M[i, j] - g * M[rr, j]) % p
        piv[rr] = c; rr += 1
    return M[:rr], piv[:rr]

@njit(cache=True)
def stern_iter(M, piv, A1, A2, Lmask, p, ell, out, cnt):
    """M: (rk x n) systematic over the permuted columns; returns words via out[cnt] = (cols..., coefs...)."""
    rk = M.shape[0]; nb = 1
    for t in range(ell): nb *= p
    # left: pairs in A1 with coefficients (1, a); key = code of -(s restricted to L)
    n1 = A1.size; nl = n1 * (n1 - 1) // 2 * (p - 1)
    keys = np.empty(nl, dtype=np.int64); li = np.empty((nl, 3), dtype=np.int64); q = 0
    Lrows = np.flatnonzero(Lmask)
    for x in range(n1):
        for y in range(x + 1, n1):
            for a in range(1, p):
                c = 0
                for t in range(ell):
                    rw = Lrows[t]; c = c * p + (p - (M[rw, A1[x]] + a * M[rw, A1[y]]) % p) % p
                keys[q] = c; li[q, 0] = A1[x]; li[q, 1] = A1[y]; li[q, 2] = a; q += 1
    # bucket the left list (counting sort)
    start = np.zeros(nb + 1, dtype=np.int64)
    for i in range(nl): start[keys[i] + 1] += 1
    for b in range(nb): start[b + 1] += start[b]
    pos = start.copy(); order = np.empty(nl, dtype=np.int64)
    for i in range(nl): order[pos[keys[i]]] = i; pos[keys[i]] += 1
    n2 = A2.size; s = np.empty(rk, dtype=np.int64)
    for x in range(n2):
        for y in range(x + 1, n2):
            for c1 in range(1, p):
                for c2 in range(1, p):
                    c = 0
                    for t in range(ell):
                        rw = Lrows[t]; c = c * p + (c1 * M[rw, A2[x]] + c2 * M[rw, A2[y]]) % p
                    for z in range(start[c], start[c + 1]):
                        i = order[z]; w = 0
                        for rw in range(rk):
                            s[rw] = (M[rw, li[i, 0]] + li[i, 2] * M[rw, li[i, 1]] + c1 * M[rw, A2[x]] + c2 * M[rw, A2[y]]) % p
                            if s[rw] != 0:
                                w += 1
                        if w != 3: continue
                        j = cnt[0]
                        if j >= out.shape[0]: continue
                        cnt[0] += 1
                        out[j, 0] = li[i, 0]; out[j, 7] = 1
                        out[j, 1] = li[i, 1]; out[j, 8] = li[i, 2]
                        out[j, 2] = A2[x]; out[j, 9] = c1
                        out[j, 3] = A2[y]; out[j, 10] = c2
                        u = 4
                        for rw in range(rk):
                            if s[rw] != 0:
                                out[j, u] = piv[rw]; out[j, u + 7] = (p - s[rw]) % p; u += 1

rng = np.random.default_rng([rseed, draw]); ck = out + ".ckpt.json"
found, it0, first_seen = {}, 0, {}
if os.path.exists(ck):
    z = json.load(open(ck)); it0 = z["iters"]; found = {tuple(map(tuple, json.loads(kk))): v for kk, v in z["found"].items()}
    rng = np.random.default_rng([rseed, draw, it0])
def save(it):
    tmp = ck + ".tmp"; json.dump({"iters": it, "found": {json.dumps([list(a), list(b)]): v for (a, b), v in found.items()}}, open(tmp, "w")); os.replace(tmp, ck)
t0 = time.time(); buf = np.zeros((200_000, 14), dtype=np.int64); cnt = np.zeros(1, dtype=np.int64)
for it in range(it0, iters):
    perm = rng.permutation(nc)
    M, pv = systematic(Gc[:, perm], p, INV); rk = M.shape[0]
    pivset = set(pv.tolist()); A = np.array([c for c in rng.permutation(nc) if c not in pivset], dtype=np.int64)
    A1, A2 = A[: len(A) // 2].copy(), A[len(A) // 2:].copy()
    Lmask = np.zeros(rk, dtype=np.bool_); Lmask[rng.choice(rk, ell, replace=False)] = True
    cnt[0] = 0; stern_iter(M, pv, A1, A2, Lmask, p, ell, buf, cnt)
    for row in buf[: cnt[0]]:
        cols_ = perm[row[:7]]; cf = row[7:14]; o = np.argsort(cols_); cols_ = cols_[o]; cf = cf[o]
        cf = cf * INV[cf[0]] % p
        key = (tuple(int(x) for x in cols_), tuple(int(x) for x in cf))
        if key not in found:
            v = np.zeros(nc, dtype=np.int64); v[list(key[0])] = key[1]; assert not ((Gc @ v) % p).any()
            found[key] = {"iter": it, "outputs": int(((H1c @ v) % p != 0).sum())}
    if (it + 1) % 200 == 0:
        save(it + 1); print(f"iter {it+1}: {len(found)} classes, last new at {max([f['iter'] for f in found.values()] or [0])} ({time.time()-t0:.0f}s)", flush=True)
save(iters)
po = np.zeros(H1c.shape[0], dtype=np.int64)
for (s_, c_), v in found.items():
    vv = np.zeros(nc, dtype=np.int64); vv[list(s_)] = c_; po += ((H1c @ vv) % p != 0) * (p - 1)
res = {"draw_seed": draw, "rng_seed": rseed, "ell": ell, "iters": iters, "block_shape": list(Gc.shape), "classes_found": len(found),
       "last_new_iter": max([f["iter"] for f in found.values()] or [0]), "per_output": po.tolist(),
       "classes": [{"supp": list(a), "coef": list(b), **v} for (a, b), v in sorted(found.items())]}
cen = ROOT + "/runs/certify/census7_k270_seed%d.json" % draw
if os.path.exists(cen):
    cc = json.load(open(cen)); res["census_classes"] = cc["weight7_block_classes"]; res["per_output_matches_census"] = cc["per_output"] == res["per_output"]
json.dump(res, open(out, "w"), indent=1); print({k_: v for k_, v in res.items() if k_ not in ("classes", "per_output")})
