"""Cyclic / BCH code engine over F_p for the triorthogonal frontier (D_PLAN Rank 1).

n = p^2 - 1 so gcd(n,p)=1 and ord_n(p)=2 (cosets size 1 or 2).
"""
from __future__ import annotations
import numpy as np
import galois


def cyclotomic_cosets(n, p):
    """Return list of p-cyclotomic cosets mod n (each a sorted tuple), covering 0..n-1."""
    seen = [False] * n
    cosets = []
    for s in range(n):
        if seen[s]:
            continue
        c = []
        x = s
        while not seen[x]:
            seen[x] = True
            c.append(x)
            x = (x * p) % n
        cosets.append(tuple(sorted(c)))
    return cosets


def coset_of(s, n, p):
    c = []
    x = s % n
    while x not in c:
        c.append(x)
        x = (x * p) % n
    return tuple(sorted(c))


def alpha_field(n, p):
    """Return (GFq, alpha) where alpha is a primitive n-th root of unity in GF(p^2)."""
    GFq = galois.GF(p * p)
    alpha = GFq.primitive_element  # order p^2-1 = n
    assert int(alpha) != 0
    # verify order
    assert alpha ** n == GFq(1)
    return GFq, alpha


def gen_poly_coeffs(T, n, p, GFq, alpha):
    """Generator polynomial g(x)=prod_{s in T}(x-alpha^s); return F_p int coeffs (low->high),
    length deg+1. Raises if any coeff not in prime subfield (shouldn't happen for coset unions)."""
    if len(T) == 0:
        return np.array([1], dtype=np.int64)  # whole space, g=1
    roots = GFq([pow(int(alpha), int(s), 0) if False else alpha ** int(s) for s in T])
    g = galois.Poly.Roots(roots, field=GFq)
    coeffs_hi = g.coeffs  # GF(p^2) array, highest degree first
    out = []
    for c in coeffs_hi:
        ci = int(c)
        if ci >= p:
            raise ValueError(f"coeff {ci} not in prime subfield F_{p}; T not a coset union?")
        out.append(ci)
    out = out[::-1]  # low -> high
    return np.array(out, dtype=np.int64)


def generator_matrix(T, n, p, GFq, alpha):
    """k_dim x n generator matrix of the cyclic code with defining set T (int ndarray mod p)."""
    g = gen_poly_coeffs(T, n, p, GFq, alpha)
    degg = len(g) - 1
    kdim = n - degg
    if kdim <= 0:
        return np.zeros((0, n), dtype=np.int64)
    G = np.zeros((kdim, n), dtype=np.int64)
    for i in range(kdim):
        G[i, i:i + degg + 1] = g
    return G % p


def is_cyclic_rowspan(G, p):
    """Check rowspan(G) invariant under one cyclic shift (over F_p)."""
    if G.shape[0] == 0:
        return True
    GF = galois.GF(p)
    Gf = GF(G % p)
    shifted = np.roll(G, 1, axis=1) % p
    # each shifted row must be in rowspan(G): rank([G; shifted_row]) == rank(G)
    r0 = np.linalg.matrix_rank(Gf)
    aug = GF(np.vstack([G % p, shifted]) % p)
    return int(np.linalg.matrix_rank(aug)) == int(r0)


def defining_set_from_cosets(chosen_cosets):
    T = set()
    for c in chosen_cosets:
        T.update(c)
    return T


def Zset(T, n):
    return set(range(n)) - set(T)


def pair_ok(Z, n):
    """Z ∩ (-Z) = ∅  (self-orthogonality / pair condition, transform form)."""
    negЗ = {(-z) % n for z in Z}
    return len(Z & negЗ) == 0


def triple_ok(Z, n):
    """No j+k+l ≡ 0 mod n with j,k,l in Z (sufficient transform condition for cubic)."""
    Zl = sorted(Z)
    Zset_ = set(Z)
    # need: for all j,k in Z, (-(j+k)) mod n not in Z
    for j in Zl:
        for k in Zl:
            if (-(j + k)) % n in Zset_:
                return False
    return True
