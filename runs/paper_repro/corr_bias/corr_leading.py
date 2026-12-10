"""Seed-free leading-order prediction for same-block routing: for each weight-3 logical class of [[99,22,3]]_11 the
residual output vector is fixed (up to scale, which round two cannot see), so q(c) = fraction of the C(22,10) choices
for which [[10,1,4]]_11 accepts and fails is exact.  usage: python corr_leading.py corr_w3.json OUT.json"""
import sys, json, itertools, numpy as np
from common import mats
p = 11; G1, H1 = mats("99"); G2, H2 = mats("10"); H1 %= p; G2 %= p; H2 %= p
C = np.array(list(itertools.combinations(range(22), 10)))
cl = json.load(open(sys.argv[1]))["classes"]; rows = []
for c in cl:
    e = np.zeros(99, dtype=np.int64); e[c["supp"]] = c["coef"]; r = (H1 @ e) % p; X = r[C]
    acc = ~np.any((X @ G2.T) % p, axis=1); fail = acc & np.any((X @ H2.T) % p, axis=1)
    rows.append({"outputs": c["outputs"], "q": float(fail.mean()), "acc": float(acc.mean())})
q = np.array([x["q"] for x in rows]); o = np.array([x["outputs"] for x in rows])
res = {"mean_q": float(q.mean()), "frac_classes_contributing": float((q > 0).mean()),
       "five_output_classes_contributing": int(((q > 0) & (o == 5)).sum()), "five_output_classes": int((o == 5).sum()),
       "heavy_share_of_mean_q": float(q[o > 5].sum() / q.sum()),
       "mean_acc_frac": float(np.mean([x["acc"] for x in rows])),
       "fail_given_acc": float(q.sum() / sum(x["acc"] for x in rows)), "per_class": rows}
json.dump(res, open(sys.argv[2], "w"), indent=1); print({k: v for k, v in res.items() if k != "per_class"})
