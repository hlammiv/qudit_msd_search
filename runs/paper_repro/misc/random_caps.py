"""Sizes of random greedy caps of AG(3,7) (no three points on a line), as used in the paired-cap section of the paper.
Points are visited in random order and added when no line gets a third point; "independent" also requires that the
columns of RM_7(5,3) and of RM_7(6,3) at the chosen points stay linearly independent (needed for them to be outputs).
usage: PYTHONPATH=../../.. python3 random_caps.py [TRIALS=200] [SEED=1]  -> random_caps.json"""
import sys, json, itertools, collections, numpy as np
from qmsd.reedmuller import points, rm_generator
p = 7; trials = int(sys.argv[1]) if len(sys.argv) > 1 else 200; rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
P3 = np.asarray(points(3, p), dtype=np.int64); idx = {tuple(int(v) for v in x): i for i, x in enumerate(P3)}
dirs = sorted({min(tuple(int(v) for v in (c * np.array(d)) % p) for c in range(1, p)) for d in itertools.product(range(p), repeat=3) if any(d)})
LINES = sorted({tuple(sorted(idx[tuple(int(v) for v in (P3[a] + c * np.array(d)) % p)] for c in range(p))) for a in range(p ** 3) for d in dirs})
assert len(LINES) == 2793
THROUGH = [[] for _ in range(p ** 3)]
for li, L in enumerate(LINES):
    for x in L: THROUGH[x].append(li)
R = [np.asarray(rm_generator(r, 3, p), dtype=np.int64) % p for r in (5, 6)]

class Span:                                     # incremental row echelon form over F_p
    def __init__(self): self.rows = {}
    def reduce(self, v):
        v = v.copy() % p
        for c, r in self.rows.items():
            if v[c]: v = (v - v[c] * r) % p
        return v
    def add(self, v):
        v = self.reduce(v); nz = np.flatnonzero(v)
        if len(nz) == 0: return False
        c = int(nz[0]); v = v * pow(int(v[c]), p - 2, p) % p
        for cc in list(self.rows):
            if self.rows[cc][c]: self.rows[cc] = (self.rows[cc] - self.rows[cc][c] * v) % p
        self.rows[c] = v; return True
def grow(independent):
    cnt = np.zeros(len(LINES), dtype=np.int64); Y = []; S = [Span(), Span()]
    for x in rng.permutation(p ** 3):
        if any(cnt[l] >= 2 for l in THROUGH[x]): continue
        if independent:
            if any(not s.reduce(M[:, x]).any() for s, M in zip(S, R)): continue
            for s, M in zip(S, R): s.add(M[:, x])
        Y.append(int(x)); cnt[THROUGH[x]] += 1
    return len(Y)
out = {"trials": trials}
for name, ind in (("cap_only", False), ("cap_and_independent", True)):
    sizes = [grow(ind) for _ in range(trials)]; h = collections.Counter(sizes)
    out[name] = {"min": min(sizes), "max": max(sizes), "mean": float(np.mean(sizes)), "histogram": {str(k): h[k] for k in sorted(h)}}
print(json.dumps(out, indent=1)); json.dump(out, open("random_caps.json", "w"), indent=1)
