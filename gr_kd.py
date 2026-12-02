"""k and symplectic distance for Z_4 non-CSS stabilizer codes (standard symplectic form)."""
from __future__ import annotations
import numpy as np
from itertools import combinations, product
from primepower_msd.ringlinalg import module_size, right_kernel_howell, howell_form

def centralizer_gens(stab_rows, N, d=4):
    # v=(va|vb) commutes with g=(ga|gb) iff v . (gb | -ga) = 0
    M = []
    for g in stab_rows:
        ga, gb = g[:N], g[N:]
        M.append(np.concatenate([gb, (-ga) % d]) % d)
    M = np.array(M, dtype=int)
    return right_kernel_howell(M, d)

def compute_k(stab_rows, N, d=4):
    cg = centralizer_gens(stab_rows, N, d)
    C = module_size(cg, d)
    S = module_size(stab_rows, d)
    ratio = C // S
    # ratio = d^{2k}
    import math
    twok = round(math.log(ratio, d))
    return twok / 2, C, S

# fast membership: precompute Howell of stabilizer once
class SpanTester:
    def __init__(self, gens, n):
        self.n = n
        self.H = howell_form(gens, n)
        # precompute pivot columns
        self.piv = []
        for row in self.H:
            cols = np.nonzero(np.array(row) % n)[0]
            self.piv.append(int(cols[0]) if len(cols) else -1)
    def contains(self, v):
        n = self.n; w = [int(x) % n for x in v]
        ncols = len(w)
        for row, pc in zip(self.H, self.piv):
            if pc < 0: continue
            from math import gcd
            g = int(row[pc]) % n
            if w[pc] % g != 0: return False
            q = (w[pc] % n) // g
            if q:
                w = [(w[j]-q*int(row[j])) % n for j in range(ncols)]
        return all(x % n == 0 for x in w)

def symp(v, w, N, d=4):
    return (int(np.dot(v[:N], w[N:])) - int(np.dot(w[:N], v[N:]))) % d

def in_centralizer(v, stab_rows, N, d=4):
    for g in stab_rows:
        if symp(v, g, N, d) != 0:
            return False
    return True

def distance(stab_rows, N, d=4, cap=4):
    """min symplectic weight of v in centralizer \\ stabilizer, up to cap (else cap+1)."""
    st = SpanTester(stab_rows, d)
    nz = [list(t) for t in product(range(d), repeat=2) if t != (0,0)]  # 15 (a_i,b_i) options
    for w in range(1, cap+1):
        for pos in combinations(range(N), w):
            for vals in product(nz, repeat=w):
                v = np.zeros(2*N, dtype=int)
                for p, (ai, bi) in zip(pos, vals):
                    v[p] = ai; v[N+p] = bi
                if in_centralizer(v, stab_rows, N, d) and not st.contains(v):
                    return w
    return cap+1
