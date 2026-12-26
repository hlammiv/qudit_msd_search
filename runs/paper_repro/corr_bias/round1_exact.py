"""Exact first-round acceptance and average output error of [[99,22,3]]_11 under uniform noise, and the
second-round ([[10,1,4]]_11) output error of independent inputs at that error rate (the "engine" entry of tab:corr).

A block is accepted iff G0 e = 0, and output i is wrong iff (H1 e)_i != 0.  With phi = 1 - eps p/(p-1) and
W(c) = phi^(wt c) (the average of the character omega^(c.e) over the noise),
    P_acc                   = S_0 / |C0|,                S_0 = sum over c in C0 of W(c),
    P(acc, output i right)  = (S_0 + (p-1) S_i) / (p |C0|),   S_i = sum over c in C0 of W(h_i + c),
where C0 is the row space of G0 and h_i is row i of H1.  Only the weight distributions of C0 and of its 22 cosets
h_i + C0 are needed (11^6 words each), so this does not require the full curve of the code.
usage: PYTHONPATH=../../.. python3 round1_exact.py [EPS=0.03]  -> round1_exact.json"""
import sys, json, itertools, numpy as np
from common import mats
from qmsd.performance import profile_exact
p = 11; eps = float(sys.argv[1]) if len(sys.argv) > 1 else 0.03
G0, H1 = mats("99"); G0 %= p; H1 %= p; n = G0.shape[1]

def basis(M):                                   # row-reduced basis of the row space over F_p
    M = M.copy() % p; rows = []; r = 0
    for c in range(M.shape[1]):
        piv = next((i for i in range(r, len(M)) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]; M[r] = M[r] * pow(int(M[r, c]), p - 2, p) % p
        for i in range(len(M)):
            if i != r and M[i, c]: M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == len(M): break
    return M[:r]
B = basis(G0); r0 = len(B)
assert 3 <= r0 <= 8, r0                         # small enough to enumerate
# all words of C0 in chunks: coefficients of the first r0-3 rows outside, the last three inside
tail = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int64) @ B[r0 - 3:] % p   # p^3 x n
def weight_distribution(shift):
    A = np.zeros(n + 1, dtype=np.int64)
    for head in itertools.product(range(p), repeat=r0 - 3):
        v = (np.array(head, dtype=np.int64) @ B[:r0 - 3] + shift) % p
        A += np.bincount(((tail + v) % p != 0).sum(axis=1), minlength=n + 1)
    return A
phi = 1 - eps * p / (p - 1); w = np.arange(n + 1)
W = phi ** w
A0 = weight_distribution(np.zeros(n, dtype=np.int64)); assert A0.sum() == p ** r0 and A0[0] == 1
S0 = float(A0 @ W); pacc = S0 / p ** r0
err = []
for i in range(len(H1)):
    Ai = weight_distribution(H1[i]); assert Ai.sum() == p ** r0
    err.append(1 - (S0 + (p - 1) * float(Ai @ W)) / (p * S0))
e1 = float(np.mean(err))
G2, H2 = mats("10"); prof = profile_exact(G2 % p, H2 % p, p)
out = {"code": "[[99,22,3]]_11", "eps": eps, "rank_G0": r0, "P_acc": pacc, "P_acc_over_(1-eps)^n": pacc / (1 - eps) ** n,
       "eps_out_avg": e1, "eps_out_per_output_min_max": [float(min(err)), float(max(err))],
       "round2_code": "[[10,1,4]]_11", "round2_eps_out_independent_inputs": float(prof.eps_out(e1))}
for s in (1, 2, 3):                              # sampled first-round values of corr_round2.py, for comparison
    try:
        d = json.load(open(f"corr_round2_seed{s}.json"))
        out[f"seed{s}"] = {"sampled_eps_out_avg": d["round1"]["eps_out_avg"], "accepted": d["round1"]["accepted"],
                           "sampled_P_acc": d["round1"]["accepted"] / d["round1"]["shots"],
                           "same_block_over_exact_engine": d["same_block_enumeration"]["eps2_same"] / out["round2_eps_out_independent_inputs"]}
    except FileNotFoundError: pass
print(json.dumps(out, indent=1)); json.dump(out, open("round1_exact.json", "w"), indent=1)
