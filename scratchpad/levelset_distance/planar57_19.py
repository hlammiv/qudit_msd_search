"""p = 19 level-set code [[123284,7037,d]]_19: exclude every kernel word e with v = g*e a MINIMUM-weight word
of RM_19(52,4) (weight 57).  By Delsarte-Goethals-MacWilliams (q prime; Leducq FFA 2012 new proof) such v is
   v = kappa * 1_pi * prod_{j=1}^{16} (l - w_j)  on a plane pi,
i.e. supported on 3 parallel lines L_1, L_2, L_3 of pi at transversal positions y_1, y_2, y_3, constant on each
line with value c_i = kappa / prod_{k != i}(y_i - y_k)  (Wilson's theorem).  v vanishes on O, so all three
lines miss O.  e is a kernel word iff sum_i c_i A(L_i) = 0 for all checks, A(L) = sum_{x in L} psi(x), i.e.
iff the second divided difference [y1,y2,y3] A = 0  <=>  (A2-A1)/(y2-y1) = (A3-A1)/(y3-y1).
Every (plane, parallel class, triple) is visited once: direction v of the lines, quotient F^4/<v> = F^3,
the plane = a line of the quotient, y = coordinate along that quotient line.
usage: planar57_19.py g0_p19.npz OUT.json [ndirs_limit]"""
import sys, json, time, itertools, numpy as np, numba as nb
from ld_common import load, grid, directions

t0 = time.time()
import os
Z = np.load(sys.argv[1]); psi = Z["psi"].astype(np.int64); p = int(Z["p"]); assert p == 19
psi = psi[: int(os.environ.get("JMAX", psi.shape[0]))]          # control runs: few checks -> survivors expected
J = psi.shape[0]
D = load(p, root="../.."); inO = D["inO"]; P = grid(p)
dirs = directions(p, 4)
lim = int(sys.argv[3]) if len(sys.argv) > 3 else len(dirs)
w3 = np.array(directions(p, 3), dtype=np.int64)                       # 381 quotient directions
INV = np.array([0] + [pow(a, p - 2, p) for a in range(1, p)], dtype=np.int64)


@nb.njit(cache=True)
def scan(A, free, w3, INV, p):
    """A: p^3 x J (quotient point -> line sums), free: lines missing O.  Returns candidate triples."""
    J = A.shape[1]
    out = [(0, 0, 0, 0, 0)][:0]
    ys = np.empty(p, dtype=np.int64); qs = np.empty(p, dtype=np.int64)
    slope = np.empty((p, J), dtype=np.int64)
    for wi in range(w3.shape[0]):
        w = w3[wi]
        i0 = 0
        while w[i0] == 0:
            i0 += 1
        # base points: quotient points with coordinate i0 equal to 0
        for bb in range(p * p):
            b = np.zeros(3, dtype=np.int64); c = 0
            for t in range(3):
                if t == i0:
                    continue
                b[t] = (bb // (p ** c)) % p; c += 1
            n = 0
            for y in range(p):
                key = 0
                for t in range(3):
                    key += ((b[t] + y * w[t]) % p) * (p ** t)
                if free[key]:
                    ys[n] = y; qs[n] = key; n += 1
            if n < 3:
                continue
            for i1 in range(n - 2):
                m = 0
                for i2 in range(i1 + 1, n):
                    slope[i2, 0] = ((A[qs[i2], 0] - A[qs[i1], 0]) * INV[(ys[i2] - ys[i1]) % p]) % p
                for i2 in range(i1 + 1, n):
                    for i3 in range(i2 + 1, n):
                        if slope[i2, 0] != slope[i3, 0]:
                            continue
                        same = True
                        iv2 = INV[(ys[i2] - ys[i1]) % p]; iv3 = INV[(ys[i3] - ys[i1]) % p]
                        for jj in range(1, J):
                            if ((A[qs[i2], jj] - A[qs[i1], jj]) * iv2) % p != ((A[qs[i3], jj] - A[qs[i1], jj]) * iv3) % p:
                                same = False; break
                        if same:
                            out.append((wi, bb, ys[i1], ys[i2], ys[i3]))
    return out


@nb.njit(cache=True)
def line_sums(psiT, inO, key, p, J):
    A = np.zeros((p ** 3, J), dtype=np.int64); nO = np.zeros(p ** 3, dtype=np.int64)
    for x in range(key.shape[0]):
        k = key[x]
        if inO[x]:
            nO[k] += 1
        for jj in range(J):
            A[k, jj] += psiT[x, jj]
    return A % p, nO

psiT = np.ascontiguousarray(psi.T)
tested = 0; cands = []; start = 0
import os.path
if os.path.exists(sys.argv[2] + '.partial'):
    _pp = json.load(open(sys.argv[2] + '.partial')); start = _pp['dirs_done']; cands = [tuple(c) for c in _pp['candidates']]
    print('resuming at direction', start, flush=True)
for di in range(start, lim):
    v = dirs[di]
    v = np.array(v); j = int(np.nonzero(v)[0][0]); lam = P[:, j]
    Q = np.delete((P - np.outer(lam, v)) % p, j, axis=1); key = Q @ (p ** np.arange(3))
    A, nO = line_sums(psiT, inO, key, p, J)
    free = nO == 0
    res = scan(A, free, w3, INV, p)
    for c in res:
        cands.append((di,) + tuple(int(x) for x in c))
    if di % 200 == 0:
        print(f"  dir {di}/{lim}: candidates {len(cands)} ({time.time()-t0:.0f}s)", flush=True)
        json.dump({"dirs_done": di + 1, "candidates": cands}, open(sys.argv[2] + ".partial", "w"))
res = {"p": p, "J": J, "directions": lim, "total_directions": len(dirs), "candidates": cands, "seconds": round(time.time() - t0)}
json.dump(res, open(sys.argv[2], "w"), indent=1)
print({k: (v if k != "candidates" else len(v)) for k, v in res.items()}, flush=True)
