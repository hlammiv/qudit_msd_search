"""Round two ([[10,1,4]]_11) fed by the round-one outputs of [[99,22,3]]_11 stored by corr_mc.py.
usage: PYTHONPATH=. python corr_round2.py IN.npz OUT.json [PREFIX_SHOTS=1e7] [SEED=7]"""
import sys, json, itertools, time, numpy as np
from common import mats
from qmsd.performance import profile_exact
z = np.load(sys.argv[1]); R = z["R"].astype(np.int64); cum = z["cum"]; B = int(z["batch"])
prefix = int(float(sys.argv[3])) if len(sys.argv) > 3 else 10_000_000
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 7)
p = 11; G2, H2 = mats("10"); G2 %= p; H2 %= p; G1, H1 = mats("99"); n2, k1 = 10, R.shape[1]
Nacc = len(R); nf = (R != 0).sum(axis=1); fidx = np.flatnonzero(nf > 0); res = {}
res["round1"] = {"shots": int(z["shots"]), "eps": float(z["eps"]), "seed": int(z["seed"]), "accepted": Nacc,
                 "failing_blocks": len(fidx), "block_error": len(fidx) / Nacc,
                 "mean_wrong_outputs": float(nf[fidx].mean()), "blocks_exactly5": int((nf == 5).sum()),
                 "wrong_outputs_histogram": {int(u): int((nf[fidx] == u).sum()) for u in np.unique(nf[fidx])},
                 "eps_out_avg": float(nf.sum() / (Nacc * k1))}
def r2(X):
    """accept / fail flags of round-two blocks X (N x 10)."""
    acc = ~np.any((X @ G2.T) % p, axis=1); fail = acc & np.any((X @ H2.T) % p, axis=1); return acc, fail
# exact enumeration over all C(22,10) choices, outputs in index order
C = np.array(list(itertools.combinations(range(k1), n2)), dtype=np.int64)
q, nacc_ch, nfail_ch = [], [], []
for i in fidx:
    acc, fail = r2(R[i][C]); q.append(fail.mean()); nacc_ch.append(int(acc.sum())); nfail_ch.append(int(fail.sum()))
q = np.array(q); eps2 = q.sum() / Nacc
boot = np.array([(q * rng.poisson(1.0, len(q))).sum() / Nacc for _ in range(20000)])
heavy = nf[fidx] >= 10
res["same_block_enumeration"] = {"choices_per_block": len(C), "eps2_same": eps2, "bootstrap_sd": float(boot.std()),
    "bootstrap_68": [float(np.percentile(boot, 16)), float(np.percentile(boot, 84))],
    "blocks_contributing": int((q > 0).sum()), "blocks_ge10_wrong": int(heavy.sum()),
    "share_from_ge10_wrong": float(q[heavy].sum() / q.sum()), "max_block_share": float(q.max() / q.sum()),
    "frac_choices_accepted_from_failing_blocks": sum(nacc_ch) / (len(fidx) * len(C)),
    "frac_accepted_choices_that_fail": sum(nfail_ch) / max(sum(nacc_ch), 1),
    "per_block": [{"block": int(i), "wrong": int(nf[i]), "q": float(qq)} for i, qq in zip(fidx, q)]}
# random ordered choices
M = 2_000_000; qo = []
for i in fidx:
    tot = 0
    for _ in range(M // 200_000):
        perm = np.argsort(rng.random((200_000, k1)), axis=1)[:, :n2]
        tot += int(r2(R[i][perm])[1].sum())
    qo.append(tot / M)
qo = np.array(qo)
res["same_block_random_ordered"] = {"samples_per_block": M, "eps2": float(qo.sum() / Nacc),
    "bootstrap_sd": float(np.std([(qo * rng.poisson(1.0, len(qo))).sum() / Nacc for _ in range(20000)]))}
# direct simulation: first 10 outputs of every accepted block of the first PREFIX shots
nb = prefix // B; Np = int(cum[nb - 1]); acc, fail = r2(R[:Np, :n2])
res["direct_same_block_first10"] = {"prefix_shots": nb * B, "round2_blocks": Np, "accepted": int(acc.sum()), "failed": int(fail.sum())}
acc, fail = r2(R[:, :n2])
res["direct_same_block_first10_fullrun"] = {"round2_blocks": Nacc, "accepted": int(acc.sum()), "failed": int(fail.sum())}
# pooled outputs, shuffled across blocks
flat = R.reshape(-1)[rng.permutation(R.size)]; Nb = flat.size // n2
acc, fail = r2(flat[:Nb * n2].reshape(Nb, n2))
res["pooled"] = {"round2_blocks": Nb, "accepted": int(acc.sum()), "failed": int(fail.sum()), "upper95": 3 / int(acc.sum())}
prof = profile_exact(G2, H2, p); e1 = res["round1"]["eps_out_avg"]
res["engine"] = {"eps_in_round2": e1, "f2_eps_out": float(prof.eps_out(e1)), "ratio_same_over_engine": eps2 / float(prof.eps_out(e1))}
json.dump(res, open(sys.argv[2], "w"), indent=1)
print(json.dumps({k: (v if k != "same_block_enumeration" else {kk: vv for kk, vv in v.items() if kk != "per_block"}) for k, v in res.items()}, indent=1))
