"""One-point algebraic-geometry codes on elliptic and genus-2 curves over a prime field: are any triorthogonal?

Curves y^2 = f(x) with f monic and squarefree of degree 3 (elliptic, f = x^3 + a x + b, all nonsingular (a, b)) or
degree 5 (genus 2, all monic squarefree quintics), which have one point P at infinity.  L(alpha P) has the basis
x^i y^j with j in {0, 1} and pole order 2 i + deg(f) j <= alpha.  The code is the evaluation of L(alpha P) at the N
affine rational points.  It is triorthogonal when sum_P f g = 0 and sum_P f g h = 0 (mod p) for all f, g, h in
L(alpha P), repeated functions included (the condition of qmsd.triorthogonal.is_triorthogonal, checked here on the
basis).  Tested: every alpha >= 2 for which the code has dimension at least 2 and is not the whole space F_p^N.
"with_y" counts the codes whose functions include y (alpha >= deg f).  For alpha < deg f the code is spanned by powers
of x alone; when every x in F_p carries two points (N = 2p) it is a Reed-Solomon code with each column repeated, which
is triorthogonal for the same reason as the Reed-Solomon code and is not a code on the curve in any useful sense.
usage: python3 ag_probe.py  -> ag_probe.json"""
import json, itertools, numpy as np

def squarefree(f, p):                          # f: coefficients, highest degree first; gcd(f, f') = 1 over F_p
    def trim(a):
        while a and a[0] % p == 0: a = a[1:]
        return [c % p for c in a]
    def rem(a, b):
        a = trim(a)
        while len(a) >= len(b):
            q = a[0] * pow(b[0], p - 2, p) % p
            a = trim([(a[i] - q * b[i]) % p if i < len(b) else a[i] for i in range(len(a))][1:]) if True else a
            if not a: break
        return a
    d = len(f) - 1; a, b = trim(f), trim([c * (d - i) for i, c in enumerate(f[:-1])])
    while b: a, b = b, rem(a, b)
    return len(a) == 1

def rank(M, p):
    M = M.copy() % p; r = 0
    for c in range(M.shape[1]):
        piv = next((i for i in range(r, len(M)) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]; M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        for i in range(len(M)):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == len(M): break
    return r

def triorthogonal(B, p):
    if ((B @ B.T) % p).any(): return False
    T = np.einsum("an,bn->abn", B, B) % p
    return not (np.einsum("abn,cn->abc", T, B) % p).any()

def probe(p, deg):
    res = {"curves": 0, "tests": 0, "tests_with_y": 0, "triorthogonal": 0, "triorthogonal_with_y": 0, "pass_list": [], "affine_points_min_max": None}; Ns = []
    for tail in itertools.product(range(p), repeat=(2 if deg == 3 else 5)):
        f = [1, 0, *tail] if deg == 3 else [1, *tail]
        if not squarefree(f, p): continue
        pts = [(x, y) for x in range(p) for y in range(p) if (y * y - sum(c * pow(x, len(f) - 1 - i, p) for i, c in enumerate(f))) % p == 0]
        N = len(pts); res["curves"] += 1; Ns.append(N)
        if N < 3: continue
        X = np.array([q[0] for q in pts], dtype=np.int64); Y = np.array([q[1] for q in pts], dtype=np.int64)
        for alpha in range(2, 2 * N + 2 * deg):
            rows = [(X ** 0 * 0 + np.array([pow(int(x), i, p) for x in X])) * (Y if j else 1) % p
                    for j in (0, 1) for i in range(alpha // 2 + 1) if 2 * i + deg * j <= alpha]
            B = np.array(rows, dtype=np.int64) % p; r = rank(B, p)
            if r < 2: continue
            if r >= N: break
            res["tests"] += 1; uses_y = alpha >= deg; res["tests_with_y"] += uses_y
            if triorthogonal(B, p):
                res["triorthogonal"] += 1; res["triorthogonal_with_y"] += uses_y
                res["pass_list"].append({"f": f, "alpha": alpha, "N": N, "dim": r, "uses_y": uses_y})
    res["affine_points_min_max"] = [min(Ns), max(Ns)]; return res

out = {"elliptic": {str(p): probe(p, 3) for p in (7, 11, 13)}, "genus2": {"7": probe(7, 5)}}
print(json.dumps(out, indent=1)); json.dump(out, open("ag_probe.json", "w"), indent=1)
