"""Small-code definitions (as in docs/aanha_mc_guide/make_figures.py) and exact values two ways:
(1) the repo engine qmsd.performance.profile_exact (avg), (2) an independent character-sum formula:
P(G0 e = 0 [, h e = 0]) = p^-dim sum_w A_w (1 - eps p/(p-1))^w with A_w the weight enumerator of
span(G0 [, h]) (exact integers, exact rational arithmetic).
usage: small_codes.py OUT.json"""
import sys, json, itertools
from fractions import Fraction
import numpy as np
from qmsd.performance import canonical_logical_rows, profile_exact, record_matrices
from qmsd.reedmuller import r_max, rm_generator
from qmsd.results import load_result_catalog
from qmsd.triorthogonal import build_triorthogonal_code

def rm_k1(p, m):
    r = r_max(m, p); G = rm_generator(r, m, p)
    return build_triorthogonal_code(p, m, r, [1], G=G)["G0"], canonical_logical_rows(G, [0], p)

def codes():
    cat = load_result_catalog()
    r44 = next(r for r in cat if r.p == 7 and r.n == 44 and r.k == 5 and r.puncture_columns)
    r18 = next(r for r in cat if r.p == 23 and r.n == 18 and r.k == 5)
    out = {"[[8,1,2]]_3": (3, rm_k1(3, 2), "rm_k1(3,2)"), "[[44,5,3]]_7": (7, record_matrices(r44), r44.artifact_id),
           "[[18,5,4]]_23": (23, record_matrices(r18), r18.artifact_id)}
    return {k: (p, (np.asarray(G0, dtype=np.int64) % p, np.asarray(H1, dtype=np.int64) % p), src) for k, (p, (G0, H1), src) in out.items()}

def weight_enum(M, p):
    M = np.asarray(M, dtype=np.int64) % p; r, n = M.shape
    A = np.zeros(n + 1, dtype=np.int64)
    U = np.array(list(itertools.product(range(p), repeat=r)), dtype=np.int64)
    for s in range(0, len(U), 200_000):
        w = ((U[s:s + 200_000] @ M) % p != 0).sum(axis=1); A += np.bincount(w, minlength=n + 1)
    return A  # counts over all p^r combinations (handles dependent rows automatically)

def charsum_prob(A, r, p, eps):
    f = 1 - eps * p / (p - 1)
    return sum(Fraction(int(a)) * f ** w for w, a in enumerate(A)) / Fraction(p) ** r

def exact_both(G0, H1, p, eps_list):
    prof = profile_exact(G0, H1, p, kinds=("avg",))
    A0 = weight_enum(G0, p); Ai = [weight_enum(np.vstack([G0, H1[i]]), p) for i in range(H1.shape[0])]
    res = {}
    for e in eps_list:
        ef = Fraction(e).limit_denominator(10 ** 9)
        pa = charsum_prob(A0, G0.shape[0], p, ef)
        fails = [pa - charsum_prob(Ai[i], G0.shape[0] + 1, p, ef) for i in range(H1.shape[0])]
        eo = sum(fails) / (len(fails) * pa)
        res[str(e)] = {"engine_P_acc": float(prof.p_accept(e)), "engine_eps_out_avg": float(prof.eps_out(e, "avg")),
                       "charsum_P_acc": float(pa), "charsum_eps_out_avg": float(eo),
                       "charsum_eps_out_per_output": [float(f / pa) for f in fails]}
    return res

if __name__ == "__main__":
    out = {}
    for name, (p, (G0, H1), src) in codes().items():
        out[name] = {"p": p, "n": int(G0.shape[1]), "k": int(H1.shape[0]), "rows_G0": int(G0.shape[0]), "source": src,
                     "exact": exact_both(G0, H1, p, [0.2, 0.1, 0.05, 0.02])}
        print(name, json.dumps(out[name]["exact"], indent=0), flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
