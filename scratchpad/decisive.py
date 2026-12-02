"""DECISIVE EXPERIMENT, STEP 1: does ENCODING preserve the genuine ring-CCZ, or does hosting force
the induced logical to COLLAPSE (associator even)?

Setup: 3 identical copies of a base Z_4 CSS code (X-stab module M_X gen S, logical-X gen g, k0=1).
Transversal physical ring-CCZ across corresponding sites: G = prod_i CCZ_ring(A_i,B_i,C_i),
CCZ_ring(x,y,z)=i^{xyz}.  Induced logical (if hosted) is a 3-ququart gate with phase i^{m p q r},
m = sum_i g_i^3 mod 4 (the ASSOCIATOR).  m ODD => genuine logical ring-CCZ; m even => collapse.

Symbolic hosting conditions (derived; expand sum_i (v_p+a)(v_q+b)(v_r+c), kill all stabilizer terms):
  H1: sum_i g_i^2 s_i  = 0 mod 4   for all s in M_X
  H2: sum_i g_i s_i s'_i = 0 mod 4 for all s,s' in M_X
  H3: sum_i s_i s'_i s''_i = 0 mod 4 for all s,s',s'' in M_X
Magic:   m = sum_i g_i^3 mod 4 must be an ODD unit (1 or 3).
We CROSS-VALIDATE these against a dense 3-copy simulation, then SEARCH base codes for H1-3 & m odd.
"""
import numpy as np, sys, itertools as it, random
sys.path.insert(0, '/home/hlamm/Desktop/QC/prime_msd')
from primepower_msd.weyl import clock_X, clock_Z
d = 4

# ---------------- symbolic conditions ----------------
def Sgen(S):
    """enumerate module M_X from generator rows S (over Z_4)."""
    n = len(S[0]) if S else 0
    elems = {tuple([0]*n)}
    for combo in it.product(range(4), repeat=len(S)):
        v = [0]*n
        for c, s in zip(combo, S):
            for i in range(n):
                v[i] = (v[i] + c*s[i]) % 4
        elems.add(tuple(v))
    return [list(e) for e in elems]

def hosts_symbolic(S, g, n):
    """H1-H3 are multilinear in the stabilizers, so checking GENERATORS suffices (and is necessary).
    Polynomial in len(S); NO module enumeration."""
    for a in S:                                                # H1: linear in a
        if sum(g[i]*g[i]*a[i] for i in range(n)) % 4 != 0:
            return False
    for a in S:                                                # H2: bilinear in (a,b)
        for b in S:
            if sum(g[i]*a[i]*b[i] for i in range(n)) % 4 != 0:
                return False
    for a in S:                                                # H3: trilinear in (a,b,c)
        for b in S:
            for c in S:
                if sum(a[i]*b[i]*c[i] for i in range(n)) % 4 != 0:
                    return False
    return True

def associator(g, n):
    return sum(g[i]**3 for i in range(n)) % 4

# ---------------- dense cross-validation (n0 small) ----------------
X1, Z1 = clock_X(d), clock_Z(d)
def kron(ms):
    o = np.array([[1.0+0j]])
    for m in ms: o = np.kron(o, m)
    return o
def Xp(a): return np.linalg.matrix_power(X1, a % d)
def Zp(b): return np.linalg.matrix_power(Z1, b % d)

def block_codeword(g, S, n0, p):
    """|p_L> on one block = uniform superposition over { p*g + m : m in M_X } (computational basis)."""
    MX = Sgen(S)
    dim = d**n0
    vec = np.zeros(dim, dtype=complex)
    for m in MX:
        x = [(p*g[i] + m[i]) % d for i in range(n0)]
        idx = 0
        for xi in x: idx = idx*d + xi
        vec[idx] += 1.0
    nrm = np.linalg.norm(vec)
    return vec/nrm if nrm > 0 else vec

def dense_validate(S, g, n0):
    """Build 3 copies, transversal CCZ_ring, return (hosts_dense, m_dense) and compare to symbolic."""
    # logical basis on one block
    blk = {p: block_codeword(g, S, n0, p) for p in range(d)}
    # 3-copy logical states |p,q,r> = blk[p] x blk[q] x blk[r]
    N = 3*n0
    dim = d**N
    # transversal CCZ_ring phase on full computational basis: sum over site i of (A_i)(B_i)(C_i)
    # site i in block A = qudit i, block B = qudit n0+i, block C = qudit 2n0+i
    phase = np.zeros(dim, dtype=complex)
    for idx in range(dim):
        xs = []; t = idx
        for _ in range(N): xs.append(t % d); t //= d
        xs = xs[::-1]
        Phi = sum(xs[i]*xs[n0+i]*xs[2*n0+i] for i in range(n0)) % 4
        phase[idx] = np.exp(2j*np.pi*Phi/4)
    G = phase  # diagonal
    # check hosting + extract logical phase
    hosts = True; fvals = {}
    for p in range(d):
        for q in range(d):
            for r in range(d):
                psi = np.kron(np.kron(blk[p], blk[q]), blk[r])
                Gpsi = G*psi
                # is Gpsi proportional to psi (same logical state)?  overlap
                ov = np.vdot(psi, Gpsi)
                if abs(abs(ov) - 1.0) > 1e-6:
                    hosts = False
                fvals[(p,q,r)] = ov
    m_dense = None
    if hosts:
        # logical phase f(p,q,r) = arg(ov)*4/2pi mod 4 ; associator = mixed 3rd diff
        def f(p,q,r): return round((np.angle(fvals[(p,q,r)]) % (2*np.pi))/(2*np.pi)*4) % 4
        m_dense = (f(1,1,1)-f(1,1,0)-f(1,0,1)-f(0,1,1)+f(1,0,0)+f(0,1,0)+f(0,0,1)-f(0,0,0)) % 4
    return hosts, m_dense

if __name__ == "__main__":
    print("=== CROSS-VALIDATE symbolic conditions vs dense (n0=2 base codes) ===")
    random.seed(1)
    n0 = 2
    checked = 0; agree = 0
    for trial in range(40):
        # random base: 1 X-stab gen + a logical g (n0=2)
        S = [[random.randrange(4) for _ in range(n0)]]
        if all(x == 0 for x in S[0]): continue
        g = [random.randrange(4) for _ in range(n0)]
        if all(x == 0 for x in g): continue
        hs = hosts_symbolic(S, g, n0); ms = associator(g, n0)
        hd, md = dense_validate(S, g, n0)
        ok = (hs == hd) and (not hs or (ms % 2) == (md % 2))
        checked += 1; agree += ok
        if not ok:
            print(f"  DISAGREE S={S} g={g}: sym(hosts={hs},m={ms}) dense(hosts={hd},m={md})")
    print(f"  agree {agree}/{checked}")
    print("CROSSVAL", "PASS" if agree == checked and checked > 0 else "FAIL")
