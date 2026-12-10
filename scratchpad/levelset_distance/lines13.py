"""p = 13 level-set code [[26287,2274,d]]_13: exclude every kernel word e whose v = g*e is supported on
at most two lines.  v is a word of RM_13(36,4) (the line code of AG(4,13)) vanishing on O, and e is a
kernel word iff sum_x v(x) psi_j(x) = 0 for every c_j in G0 (psi_j = c_j/g, file from g0_checks.py).

Words of the line code supported on <= 2 lines (derivation in NOTES.md):
  (1) c 1_L                                    weight 13,          L in N
  (2) c1 1_L1 + c2 1_L2, L1, L2 distinct      weight 24/25/26,    any relative position
  (3) L1 || L2, v = a1 + lam on L1, a2 - lam on L2 (lam affine, lam(dir) = 1)   weight 24
For each line L: A(L) = sum_{x in L} psi(x), Alam(L) = sum_{x in L} lam(x) psi(x)  (vectors in F^J).
  (1) passes iff L cap O = {} and A(L) = 0.
  (2) passes iff c1 A(L1) + c2 A(L2) = 0 with v = 0 on O: either both lines miss O and A(L1) ~ A(L2)
      projectively, or both meet O in the same single point X = L1 cap L2 and A(L1) = A(L2) (c2 = -c1).
  (3) passes iff Alam(L1) + a1 A(L1) = Alam(L2) - a2 A(L2); a line meeting O in one point X forces
      a = -lam(X) on L1 (a2 = lam(X) on L2): collisions of the point sets {Alam(L) + a A(L)}.
Any surviving candidate is printed; none surviving = no kernel word of weight <= 26 of these shapes.
usage: lines13.py g0_p13.npz OUT.json"""
import sys, json, time, numpy as np
from ld_common import load, grid, directions

t0 = time.time()
Z = np.load(sys.argv[1]); psi = Z["psi"].astype(np.int64); p = int(Z["p"]); assert p == 13
if len(sys.argv) > 3: psi = psi[: int(sys.argv[3])]          # control: few checks -> many survivors expected
J = psi.shape[0]
D = load(p, root="../.."); inO = D["inO"]; P = grid(p); NP = p ** 4
H = min(16, J)                                        # coordinates used for hashing (13^16 < 2^63); all J verified
BASE = (p ** np.arange(H)).astype(np.int64)

def normalise(V):
    """scale each row so its first nonzero entry is 1; zero rows stay zero"""
    V = V % p; nz = (V != 0); first = np.where(nz.any(1), nz.argmax(1), -1)
    inv = np.array([0] + [pow(a, p - 2, p) for a in range(1, p)])
    s = np.where(first >= 0, inv[V[np.arange(len(V)), np.maximum(first, 0)]], 0)
    return (V * s[:, None]) % p

dirs = directions(p, 4)
single = []; groupA = []; groupB = []; par_hits = []
n_lines = 0
for di, v in enumerate(dirs):
    j = int(np.nonzero(v)[0][0]); lam = P[:, j]
    Q = np.delete((P - np.outer(lam, v)) % p, j, axis=1); key = Q @ (p ** np.arange(3))
    nO = np.bincount(key, weights=inO, minlength=p ** 3).astype(np.int64)
    sO = np.bincount(key, weights=inO * lam, minlength=p ** 3).astype(np.int64)    # lam of the O point if nO == 1
    A = np.stack([np.bincount(key, weights=psi[t], minlength=p ** 3) for t in range(J)], 1).astype(np.int64) % p
    AL = np.stack([np.bincount(key, weights=psi[t] * lam, minlength=p ** 3) for t in range(J)], 1).astype(np.int64) % p
    n_lines += p ** 3
    free = np.nonzero(nO == 0)[0]; one = np.nonzero(nO == 1)[0]
    z = free[~A[free].any(1)]
    single += [(di, int(q)) for q in z]
    nzf = free[A[free].any(1)]
    An = normalise(A[nzf])
    groupA.append(np.stack([An[:, :H] @ BASE, np.full(len(nzf), di), nzf], 1))
    # group B: key = (index of the O point, A exactly)
    Xpt = np.zeros(p ** 3, dtype=np.int64)
    oidx = np.nonzero(inO)[0]
    Xpt[key[oidx]] = oidx                     # valid where nO == 1
    groupB.append(np.stack([Xpt[one], A[one][:, :H] @ BASE, np.full(len(one), di), one], 1))
    # (3) parallel linear: points Alam + a A per line, within this direction
    pts = []; own = []
    for a in range(p):
        pts.append((AL[free] + a * A[free]) % p); own.append(free)
    pts.append((AL[one] - sO[one, None] * A[one]) % p); own.append(one)
    pts = np.concatenate(pts); own = np.concatenate(own)
    code = pts[:, :H] @ BASE
    o = np.lexsort((own, code)); cs, ow = code[o], own[o]
    dup = np.nonzero((cs[1:] == cs[:-1]) & (ow[1:] != ow[:-1]))[0]
    for i in dup:
        a_, b_ = o[i], o[i + 1]
        if np.array_equal(pts[a_], pts[b_]):
            par_hits.append((di, int(own[a_]), int(own[b_])))
    if di % 400 == 0:
        print(f"  dir {di}/{len(dirs)}: singles {len(single)}, parallel-linear hits {len(par_hits)} ({time.time()-t0:.0f}s)", flush=True)

def collisions(rows, keycols):
    R = np.concatenate(rows); o = np.lexsort(tuple(R[:, c] for c in reversed(keycols))); R = R[o]
    same = np.ones(len(R) - 1, dtype=bool)
    for c in keycols: same &= R[1:, c] == R[:-1, c]
    return R, np.nonzero(same)[0], len(R)

RA, dA, nA = collisions(groupA, [0]); RB, dB, nB = collisions(groupB, [0, 1])
res = {"p": p, "J": J, "lines": n_lines, "lines_missing_O_nonzero_A": nA, "lines_one_O_point": nB,
       "single_line_survivors": single, "pair_const_hash_collisions": len(dA), "pair_through_O_collisions": len(dB),
       "parallel_linear_survivors": par_hits, "seconds": round(time.time() - t0)}
# hash collisions in groups A/B use 16 coordinates; report them (each would need the full J-check)
res["pair_const_examples"] = [RA[i].tolist() + RA[i + 1].tolist() for i in dA[:20]]
res["pair_O_examples"] = [RB[i].tolist() + RB[i + 1].tolist() for i in dB[:20]]
json.dump(res, open(sys.argv[2], "w"), indent=1)
print({k: v for k, v in res.items() if not k.endswith("examples")}, flush=True)
