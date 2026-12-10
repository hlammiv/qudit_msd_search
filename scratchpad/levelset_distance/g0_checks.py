"""Random elements of the shortened check space G0 = {c in RM_p(r,4) : c|_O = 0}, and the functions
psi_j = c_j / g on N (0 on O).

A kernel word e (on N) of the level-set code satisfies sum_{x in N} e(x) c(x) = 0 for every c in G0.
Writing v = g*e (a word of RM(m(p-1)-r+delta-1, 4) vanishing on O), this reads sum_x v(x) psi_c(x) = 0.
So any single c in G0 with sum v psi_c != 0 *rigorously* excludes the candidate v (exact arithmetic).

Kernel of E (k x M, E[i,j] = monomial j at output point i) by blocked Schur-complement elimination
mod p with float32 BLAS (exact: |entries| < p, panel width b, b*(p-1)^2 < 2^24).
Every returned vector is re-verified with an exact float64 product E @ c (sums < 2^53).

usage: g0_checks.py p J OUT.npz [seed]
"""
import sys, time, numpy as np, numba as nb
from ld_common import load, monos, powtab, eval_tensor

p, J, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 12345
t0 = time.time()
D = load(p, root="../..")
r = D["r"]; O = D["O"]; k = len(O)
Ms = monos(p, r); M = len(Ms)
POW = powtab(p)
from ld_common import grid
P = grid(p)[O]
E = np.ones((k, M), dtype=np.int8)
for j, e in enumerate(Ms):
    col = np.ones(k, dtype=np.int64)
    for i in range(4):
        if e[i]:
            col = (col * POW[P[:, i], e[i]]) % p
    E[:, j] = col
print(f"p={p} r={r} k={k} M={M}: E built ({time.time()-t0:.0f}s)", flush=True)


@nb.njit(cache=True)
def panel_pivots(S, p):
    """Greedy elimination on a small block S (rows x b); returns lists of (row, col) pivots."""
    S = S.copy(); R, C = S.shape
    used = np.zeros(R, dtype=np.bool_)
    pr = np.empty(C, dtype=np.int64); pc = np.empty(C, dtype=np.int64); n = 0
    for c in range(C):
        piv = -1
        for i in range(R):
            if not used[i] and S[i, c] != 0:
                piv = i; break
        if piv < 0:
            continue
        used[piv] = True; pr[n] = piv; pc[n] = c; n += 1
        iv = 1
        for t in range(1, p):
            if (S[piv, c] * t) % p == 1:
                iv = t
        for i in range(R):
            if not used[i] and S[i, c] != 0:
                f = (S[i, c] * iv) % p
                for jj in range(c, C):
                    S[i, jj] = (S[i, jj] - f * S[piv, jj]) % p
    return pr[:n], pc[:n]


@nb.njit(cache=True)
def inv_mod(A, p):
    n = A.shape[0]; W = np.zeros((n, 2 * n), dtype=np.int64)
    W[:, :n] = A % p
    for i in range(n):
        W[i, n + i] = 1
    for c in range(n):
        piv = -1
        for i in range(c, n):
            if W[i, c] != 0:
                piv = i; break
        if piv < 0:
            raise ValueError("singular")
        if piv != c:
            for j in range(2 * n):
                t = W[c, j]; W[c, j] = W[piv, j]; W[piv, j] = t
        iv = 1
        for t in range(1, p):
            if (W[c, c] * t) % p == 1:
                iv = t
        for j in range(2 * n):
            W[c, j] = (W[c, j] * iv) % p
        for i in range(n):
            if i != c and W[i, c] != 0:
                f = W[i, c]
                for j in range(2 * n):
                    W[i, j] = (W[i, j] - f * W[c, j]) % p
    return W[:, n:].copy()


b = 384
A = E.astype(np.float32)               # active rows x queued columns
rows = np.arange(k); cols = np.arange(M)   # global ids of A's rows / columns (column order = queue order)
steps = []                              # (pivot cols global, other cols global, P11inv, A12 int8)
stall = 0
while len(rows):
    nb_ = min(b, A.shape[1])
    cand = min(len(rows), b + 32)
    S = A[:cand, :nb_].astype(np.int64)
    pr, pc = panel_pivots(S, p)
    if len(pr) == 0:
        # rotate the panel columns to the back of the queue
        order = np.r_[np.arange(nb_, A.shape[1]), np.arange(nb_)]
        A = A[:, order]; cols = cols[order]; stall += nb_
        if stall > A.shape[1]:
            raise RuntimeError("rank deficient")
        continue
    stall = 0
    rest_rows = np.setdiff1d(np.arange(len(rows)), pr)
    other = np.r_[np.arange(nb_, A.shape[1]), np.setdiff1d(np.arange(nb_), pc)]   # rest first, deferred at back
    P11 = A[np.ix_(pr, pc)].astype(np.int64)
    P11inv = inv_mod(P11, p)
    A12 = A[np.ix_(pr, other)]
    steps.append((cols[pc].copy(), cols[other].copy(), P11inv, A12.astype(np.int8)))
    if len(rest_rows):
        X = (A[np.ix_(rest_rows, pc)].astype(np.int64) @ P11inv) % p
        Xf = X.astype(np.float32)
        newA = A[np.ix_(rest_rows, other)]
        CH = 4096
        for c0 in range(0, newA.shape[1], CH):
            blk = newA[:, c0:c0 + CH] - Xf @ A12[:, c0:c0 + CH]
            newA[:, c0:c0 + CH] = np.mod(blk, p)
        A = newA
    else:
        A = A[:0]
    rows = rows[rest_rows] if len(rest_rows) else rows[:0]
    cols = cols[other]
    print(f"  step {len(steps)}: +{len(pr)} pivots, {len(rows)} rows left, {A.shape[1]} cols queued ({time.time()-t0:.0f}s)", flush=True)

free = cols                               # never pivoted
rng = np.random.default_rng(seed)
x = np.zeros((M, J), dtype=np.int64)
x[free] = rng.integers(0, p, (len(free), J))
for pcg, othg, P11inv, A12 in reversed(steps):
    rhs = (A12.astype(np.int64) @ x[othg]) % p
    x[pcg] = (-(P11inv @ rhs)) % p
xf = x.astype(np.float64)
for i0 in range(0, k, 1024):
    assert not ((E[i0:i0 + 1024].astype(np.float64) @ xf) % p).any(), "kernel vectors fail E c = 0"
print(f"kernel: {len(free)} free columns (dim G0 = {M - k}); {J} random vectors verified exactly ({time.time()-t0:.0f}s)", flush=True)

ginv = np.zeros(p, dtype=np.int64)
for a in range(1, p):
    ginv[a] = pow(a, p - 2, p)
gi = ginv[D["g"]]
psi = np.zeros((J, p ** 4), dtype=np.int8)
for j in range(J):
    qv = eval_tensor([(Ms[i], int(x[i, j])) for i in np.nonzero(x[:, j])[0]], p)
    assert not qv[D["O"]].any(), "check does not vanish on O"
    psi[j] = (qv * gi) % p
np.savez_compressed(out, p=p, r=r, coef=x.astype(np.int8), psi=psi, mons=np.array(Ms, dtype=np.int8), seed=seed)
print(f"saved {out} ({time.time()-t0:.0f}s)", flush=True)
