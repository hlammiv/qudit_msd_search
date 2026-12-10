"""Positive controls for the candidate families (no level set involved):
 p=19: the 3-parallel-line word with c_i = 1/prod_{k!=i}(y_i-y_k) is orthogonal to every polynomial of degree
       <= 19 (so it lies in RM(52,4)), and generically not to degree-20 ones.
 p=13: two-line words of lines13.py lie in RM(36,4) = RM(11,4)^perp: c1 1_L1 + c2 1_L2 (any lines) and the
       parallel linear word (a1+lam) on L1, (a2-lam) on L2; a non-matching slope (a1+lam, a2+lam) is not.
Tested against random polynomials (exact evaluation through ld_common.eval_tensor)."""
import numpy as np, itertools
from ld_common import eval_tensor, grid, monos

def randpoly(p, deg, rng, nterms=60):
    ms = [e for e in monos(p, deg) if sum(e) >= deg - 1]          # top-degree terms are what matter
    pick = rng.choice(len(ms), nterms, replace=False)
    return eval_tensor([(ms[i], int(rng.integers(1, p))) for i in pick], p)

def idx(x, p): return int(sum(int(c) * p ** i for i, c in enumerate(x)))

rng = np.random.default_rng(7)
for p, degs in ((19, (19, 20)), (13, (11, 12))):
    P = grid(p); H = {d: [randpoly(p, d, rng) for _ in range(3)] for d in degs}
    for trial in range(3):
        base = rng.integers(0, p, 4); v = np.array([1, 2, 0, 5]) % p; w = np.array([0, 1, 3, 1]) % p
        line = lambda y: [idx((base + y * w + s * v) % p, p) for s in range(p)]
        if p == 19:
            ys = [2, 7, 11]
            word = {}
            for i, y in enumerate(ys):
                c = 1
                for k in ys:
                    if k != y: c = c * (y - k) % p
                c = pow(c, p - 2, p)
                for x in line(y): word[x] = c
        else:
            word = {}
            for x in line(3): word[x] = (word.get(x, 0) + 5) % p
            u = np.array([0, 0, 1, 2]); other = [idx((base + 4 * w + t * u) % p, p) for t in range(p)]   # a skew/other line
            for x in other: word[x] = (word.get(x, 0) + 9) % p
            lam = lambda x: x % p   # placeholder
            # parallel linear pair on lines y=1,y=6 with lam = parameter s
            for s in range(p):
                word[line(1)[s]] = (word.get(line(1)[s], 0) + 2 + s) % p
                word[line(6)[s]] = (word.get(line(6)[s], 0) + 8 - s) % p
        ids = np.array(list(word)); vals = np.array([word[x] for x in ids])
        print(p, "trial", trial, {d: [int((h[ids] * vals).sum() % p) for h in H[d]] for d in degs})
    if p == 13:   # negative control: slopes with the same sign
        word = {}
        for s in range(p):
            word[line(1)[s]] = (2 + s) % p; word[line(6)[s]] = (8 + s) % p
        ids = np.array(list(word)); vals = np.array([word[x] for x in ids])
        print(p, "wrong-sign control", {d: [int((h[ids] * vals).sum() % p) for h in H[d]] for d in degs})
