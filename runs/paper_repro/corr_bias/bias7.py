"""[[7,1,3]]_7 (construction B, as in docs/aanha_mc_guide2) under single-power bias: exact eps_out at 1%, b=0.9 for
every favoured power, and sampled vs exact at 3% (4e6 shots) for b = 0, 0.5, 1.  usage: python bias7.py OUT.json"""
import sys, json, itertools, math, numpy as np
from qmsd.cyclic import construction_B
p = 7; G, H = construction_B(7, 8, {1, 4, 7}); G = np.asarray(G, dtype=np.int64) % p; H = np.asarray(H, dtype=np.int64) % p
n = G.shape[1]
allv = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
acc = allv[~np.any((allv @ G.T) % p, axis=1)]; fail = ((acc @ H.T) % p != 0).any(axis=1)
def wts(b, j):
    w = [(1 - b) / (p - 1)] * (p - 1); w[j - 1] += b; return w
def exact(eps, w):
    ww = np.array([1 - eps] + [eps * x for x in w]); pr = np.prod(ww[acc], axis=1); return float(pr.sum()), float(pr[fail].sum() / pr.sum())
res = {"shapes": [list(G.shape), list(H.shape)], "exact_eps1pct_b0.9": {f"j*={j}": exact(0.01, wts(0.9, j))[1] for j in range(1, p)}}
rng = np.random.default_rng(2026); res["sampled_eps3pct"] = {}
for b in (0, 0.5, 1):
    w = np.array(wts(b, 1)); pa, eo = exact(0.03, w); shots = 4_000_000; A = F = 0
    for s in range(0, shots, 500_000):
        m = 500_000; hit = rng.random((m, n)) < 0.03
        e = np.where(hit, rng.choice(np.arange(1, p), size=(m, n), p=w), 0)
        ok = ~np.any((e @ G.T) % p, axis=1); A += int(ok.sum()); F += int(((e[ok] @ H.T) % p != 0).any(axis=1).sum())
    sd = math.sqrt(F) / A
    res["sampled_eps3pct"][f"b={b}"] = {"accepted": A, "failed": F, "eps_out_sampled": F / A, "sd": sd, "eps_out_exact": eo,
                                        "P_acc_sampled": A / shots, "P_acc_exact": pa, "z": (F / A - eo) / (math.sqrt(eo * A) / A)}
json.dump(res, open(sys.argv[1], "w"), indent=1); print(json.dumps(res, indent=1))
