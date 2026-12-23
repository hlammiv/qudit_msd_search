"""(3) Statistics of the sampled P_acc for [[6,1,2]]_7 at eps = 1% (paper: sdim 0.94190 at 2e6 shots vs exact 0.94172).
sdim is not installed here, so: (a) exact P_acc from the repo engine record, (b) binomial sigma at the stated shot count,
(c) an independent numpy Monte Carlo of the same code-capacity model (each input qudit gets a uniformly random Z^a with
prob eta = p eps/(p-1), i.e. a nonzero error with prob eps; accept iff G0 e = 0), 10 seeds x 2e6 shots."""
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))  # repo root
import json, numpy as np
from qmsd.protocol import _rm_k1
p, eps, N = 7, 0.01, 2_000_000
rec = json.load(open(ROOT + "/qmsd/data/performance/imported-p7-n6-k1-819c5bebc113.json"))
exact = rec["P_acc_eps_0.01"]
G0, H1 = _rm_k1(p, 1); G0 = np.asarray(G0, dtype=np.int64) % p
n = G0.shape[1]
# exact by brute force over F_7^6 (117649 vectors) as an independent check of the engine value
import itertools
E = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
acc = ((E @ G0.T) % p == 0).all(1)
wt = (E != 0).sum(1)
q = eps / (p - 1)
exact_bf = float(((q ** wt) * ((1 - eps) ** (n - wt)))[acc].sum())
sigma = (exact * (1 - exact) / N) ** 0.5
paper = 0.94190
mc = []
for seed in range(10):
    rng = np.random.default_rng(seed)
    e = np.where(rng.random((N, n)) < eps, rng.integers(1, p, (N, n)), 0)
    mc.append(float(((e @ G0.T) % p == 0).all(1).mean()))
out = {"G0_shape": list(G0.shape), "exact_engine": exact, "exact_bruteforce": exact_bf, "shots": N,
       "binomial_sigma": sigma, "paper_sampled": paper, "paper_minus_exact_in_sigma": (paper - exact) / sigma,
       "numpy_mc_2e6_10seeds": mc, "numpy_mc_mean": float(np.mean(mc)), "numpy_mc_std": float(np.std(mc, ddof=1)),
       "shots_needed_for_2sigma": exact * (1 - exact) / ((paper - exact) / 2) ** 2}
print(json.dumps(out, indent=1)); json.dump(out, open("pacc_6_1_2.json", "w"), indent=1)
