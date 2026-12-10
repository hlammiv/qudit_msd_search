"""Extra estimators from the 28 per-search incidence lists: model M0 MLE (homogeneous capture), Chao2
(heterogeneity-robust lower bound), and Lincoln-Petersen over 200 random 14/14 splits."""
import json, math, numpy as np
from collections import Counter
seeds = list(range(1001, 1015)) + list(range(2001, 2015))
inc = [set(k for k, w in json.load(open(f"out/s{s}.json"))["words"].items() if w == 8) for s in seeds]
cnt = Counter(k for S in inc for k in S)
t = len(inc); Sobs = len(cnt); Q = Counter(cnt.values())
n_tot = sum(len(S) for S in inc)
# M0 MLE: maximise over N the likelihood with per-occasion capture prob p = n_tot/(N t)
def ll(N):
    p = n_tot / (N * t)
    return (math.lgamma(N + 1) - math.lgamma(N - Sobs + 1) + n_tot * math.log(p) + (N * t - n_tot) * math.log(1 - p))
Ns = np.arange(Sobs, 20000); L = np.array([ll(N) for N in Ns]); N0 = int(Ns[L.argmax()])
ci = Ns[L >= L.max() - 1.92]
chao2 = Sobs + (t - 1) / t * Q[1] ** 2 / (2 * Q[2])
rng = np.random.default_rng(0); lp = []
for _ in range(200):
    perm = rng.permutation(t); A = set().union(*[inc[i] for i in perm[:14]]); B = set().union(*[inc[i] for i in perm[14:]])
    lp.append(len(A) * len(B) / len(A & B))
out = {"occasions": t, "S_obs": Sobs, "total_captures": n_tot, "Q_k_first8": [Q[k] for k in range(1, 9)],
       "M0_MLE": N0, "M0_95CI": [int(ci.min()), int(ci.max())], "Chao2": chao2,
       "LP_random_splits_mean": float(np.mean(lp)), "LP_random_splits_sd": float(np.std(lp))}
print(json.dumps(out, indent=1)); json.dump(out, open("incidence_estimators.json", "w"), indent=1)
