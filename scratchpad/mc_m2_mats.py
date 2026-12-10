"""Build MC matrices (G0 = X-checks, H1 = per-output logical rows, p) for a certified m=2 punctured RM code.
H1 = T Gp with T G[:, S] = I_k, so output i fails on an accepted e (G0 e = 0) iff H1[i] . e != 0.
usage: mc_m2_mats.py RECORD.jsonl LABEL   ->  runs/certify/mc_mats_LABEL.npz"""
import sys, json, numpy as np, galois
from qmsd.reedmuller import rm_generator
from qmsd.triorthogonal import build_triorthogonal_code
r = [json.loads(l) for l in open(sys.argv[1]) if l.strip()][0]
p, rr, cols = r["p"], r["r"], r["puncture_columns_1indexed"]
GF = galois.GF(p)
G = np.asarray(rm_generator(rr, 2, p), dtype=np.int64) % p
C = build_triorthogonal_code(p, 2, rr, cols, G=G); assert C["full_rank"]
S = [c - 1 for c in cols]; keep = [j for j in range(G.shape[1]) if j not in set(S)]
A = GF(G[:, S])                                    # rows x k, rank k
# T (k x rows) with T A = I_k: solve A^T T^T = I via row reduction of [A^T | I]
M = np.hstack([A.T, GF.Identity(len(S))]).row_reduce()
piv = [int(np.nonzero(M[i, :G.shape[0]])[0][0]) for i in range(len(S))]
T = GF.Zeros((len(S), G.shape[0]))
# A^T x = e_i  ->  solution from reduced form: x[piv[j]] = M[j, rows + i]
for i in range(len(S)):
    for j in range(len(S)): T[i, piv[j]] = M[j, G.shape[0] + i]
assert np.array_equal(T @ A, GF.Identity(len(S)))
H1 = np.asarray(T @ GF(G[:, keep]), dtype=np.int64)
G0 = np.asarray(C["G0"], dtype=np.int64) % p
assert G0.shape[1] == H1.shape[1] == r["n"] and H1.shape[0] == r["k"]
assert not (np.asarray(GF(G0) @ GF(H1).T)).any(), "outputs must commute with X-checks"
np.savez_compressed(f"runs/certify/mc_mats_{sys.argv[2]}.npz", G0=G0, H1=H1, p=p)
print(sys.argv[2], "p", p, "G0", G0.shape, "H1", H1.shape)
