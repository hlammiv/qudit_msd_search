"""Summarize w6_bucket logs for the p31 code: bucket coverage, entry counts, and exact verification of
every HIT (union of two colliding triples -> kernel vector of G0, its weight, and whether Gp e != 0,
i.e. whether it is a logical Z operator).  usage: verify_hits.py PREFIX_G0.txt PREFIX_Gp.txt LOG..."""
import sys, itertools
def load(fn):
    L = open(fn).read().split(); p, R, n = map(int, L[:3]); v = list(map(int, L[3:]))
    return p, [v[i * n:(i + 1) * n] for i in range(R)]
p, G0 = load(sys.argv[1]); _, Gp = load(sys.argv[2])
def nullspace(M, cols):
    A = [[M[i][c] % p for c in cols] for i in range(len(M))]; piv = []; r = 0
    for c in range(len(cols)):
        k = next((i for i in range(r, len(A)) if A[i][c]), None)
        if k is None: continue
        A[r], A[k] = A[k], A[r]; iv = pow(A[r][c], p - 2, p); A[r] = [x * iv % p for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]: f = A[i][c]; A[i] = [(x - f * y) % p for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    out = []
    for fc in [c for c in range(len(cols)) if c not in piv]:
        v = [0] * len(cols); v[fc] = 1
        for i, pc in enumerate(piv): v[pc] = (-A[i][fc]) % p
        out.append(v)
    return out
done = {}; hits = {}
for fn in sys.argv[3:]:
    for l in open(fn):
        t = l.split()
        if t and t[0] == "DONE": done[int(t[1])] = (int(t[3]), int(t[5]))
        if t and t[0] == "HIT": hits.setdefault((t[1], t[-1]), []).append(tuple(map(int, t[2:5])))
NB = p * p + p + 1
print(f"buckets done {len(done)}/{NB}  missing {sorted(set(range(NB)) - set(done))[:20]}")
print(f"total entries {sum(e for e, _ in done.values())}  total dup keys {sum(d for _, d in done.values())}")
for key, grp in hits.items():
    for A, B in itertools.combinations(grp, 2):
        U = sorted(set(A) | set(B))
        for v in nullspace(G0, U):
            supp = [U[i] for i in range(len(U)) if v[i]]
            logical = any(sum(Gp[i][U[j]] * v[j] for j in range(len(U))) % p for i in range(len(Gp)))
            print("WORD weight", len(supp), "support(G0 cols, 0-idx)", supp, "coeffs", [x for x in v if x], "logical", logical)
