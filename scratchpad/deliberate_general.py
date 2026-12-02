"""Is the triorthogonality->low-distance collapse a QUQUART (d=4) quirk, or generic to d=2^n?
Replicate the Z_4 Reed-Muller triorthogonal-distance test over Z_D for D=4,8,16, and probe the
zero-divisor (2^{n-1}-torsion) distance mechanism directly.  RAM-light (ringlinalg, no dense)."""
import sys, itertools as it
sys.path.insert(0, '/home/hlamm/Desktop/QC/prime_msd'); sys.path.insert(0, '/home/hlamm/Desktop/QC/prime_msd/scratchpad')
import numpy as np
from primepower_msd.ringlinalg import right_kernel_howell, in_span
from gr_kd import distance as gr_distance, in_centralizer

def rm_rows(r, m):
    pts = [list(t) for t in it.product([0, 1], repeat=m)]; n = len(pts); rows = []
    for deg in range(r+1):
        for S in it.combinations(range(m), deg):
            row = [1]*n
            for i, p in enumerate(pts):
                v = 1
                for j in S: v *= p[j]
                row[i] = v
            rows.append(row)
    return rows, n

def in_mod(v, gens, D, n):
    return in_span([int(t) % D for t in v], [list(map(int, g)) for g in gens], D)

def test(D):
    print(f"\n===== D = {D} (Z_{D}, zero divisors: {[2**k for k in range(1,D.bit_length()-1)]}) =====")
    halftor = D // 2   # 2^{n-1}, the order-2 element
    for m in (3, 4, 5):
        rows1, n = rm_rows(1, m)
        g = rows1[0]; MX = rows1[1:]                       # logical = all-ones, M_X = x_1..x_m
        MZ = [list(map(int, v)) for v in right_kernel_howell(np.array(rows1, int) % D, D)]
        # triorthogonality for transversal CCZ: a*c in M_Z for X-stab pairs (mod D)
        allX = MX + [g]
        tri = all(in_mod([(a[i]*c[i]) % D for i in range(n)], MZ, D, n) for a in allX for c in allX)
        gen = (sum(gi**3 for gi in g) % 2 == 1)            # residue-field genuineness (same all n)
        stab = [list(a)+[0]*n for a in MX] + [[0]*n+list(b) for b in MZ]
        d = gr_distance(np.array(stab, int), n, d=D, cap=3) if stab else 0
        # zero-divisor probe: is (halftor)*e_i a weight-1 logical (in centralizer \ stab)?
        zd_logical = False
        for i in range(n):
            for which in (0, 1):                           # X-type or Z-type
                v = np.zeros(2*n, dtype=int); v[i + which*n] = halftor
                if in_centralizer(v, stab, n, D) and not in_span([int(t) % D for t in v], [list(map(int, r)) for r in stab], D):
                    zd_logical = True; break
            if zd_logical: break
        print(f"  RM(1,{m}): n={n} triorth(CCZ)={tri} genuine={gen} distance={d}  "
              f"zero-divisor wt-1 logical ({halftor}*e_i)? {zd_logical}")

if __name__ == "__main__":
    print("Q: is 'triorthogonal => low distance' a ququart quirk or generic to d=2^n?")
    for D in (4, 8, 16):
        test(D)
    print("\nKEY: genuine condition (sum g^3 odd) and the zero-divisor wt-1 logical are MOD-2 facts,")
    print("identical for every D=2^n. If distance stays capped for D=8,16 like D=4 => obstruction is GENERIC.")
