"""Validate w6_bucket against brute force on random small F_31 matrices (R=9 rows, n=45 cols).
usage: test_w6.py SEED"""
import sys, itertools, subprocess, os, numpy as np
p = 31; R, n = 9, 45
rng = np.random.default_rng(int(sys.argv[1]))
H = rng.integers(0, p, size=(R, n))
def rank(M):
    M = [list(map(int, r)) for r in M]; rk = 0; rows = len(M); cols = len(M[0]) if rows else 0
    for c in range(cols):
        piv = next((i for i in range(rk, rows) if M[i][c] % p), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; iv = pow(M[rk][c], p - 2, p)
        M[rk] = [x * iv % p for x in M[rk]]
        for i in range(rows):
            if i != rk and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f * y) % p for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
# brute: circuits of size <= 6 (via 5-subsets spans and direct small checks)
circ = set()
for w in range(1, 7):
    for T in itertools.combinations(range(n), w):
        if any(frozenset(S) <= frozenset(T) for S in circ): continue
        if rank(H[:, T].T) < w: circ.add(frozenset(T))
    print("w", w, "circuits", sum(len(c) == w for c in circ), flush=True)
fn = f"/tmp/tw6_{sys.argv[1]}.txt"; log = f"/tmp/tw6_{sys.argv[1]}.log"
with open(fn, "w") as f:
    f.write(f"{p} {R} {n}\n"); [f.write(" ".join(map(str, r)) + "\n") for r in H]
if os.path.exists(log): os.remove(log)
subprocess.run(["./w6_bucket", fn, "0", "100000", "2", log], check=True)
hits = {}
for l in open(log):
    if l.startswith("HIT"):
        _, b, a, bb, c, *_r, key = l.split(); hits.setdefault((b, key), []).append((int(a), int(bb), int(c)))
found = set()
for grp in hits.values():
    for A, B in itertools.combinations(grp, 2):
        U = frozenset(A) | frozenset(B)
        found.add(U)
c6 = {c for c in circ if len(c) == 6}
found6 = {U for U in found if U in c6}
print("brute 6-circuits", len(c6), "found", len(found6), "missing", len(c6 - found6),
      "other collision unions", len(found - c6), "small circuits", sorted(len(c) for c in circ if len(c) < 6))
