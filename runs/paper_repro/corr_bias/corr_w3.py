"""Leading-order structure of [[99,22,3]]_11: all accepted weight-3 vectors (classes up to scale) and the
number of outputs each one flips.  usage: PYTHONPATH=. python corr_w3.py OUT.json"""
import sys, json, itertools, numpy as np
from common import mats
p = 11; G0, H1 = mats("99"); n = G0.shape[1]
classes = []
for S in itertools.combinations(range(n), 3):
    A = G0[:, S] % p
    for a, b in itertools.product(range(1, p), repeat=2):      # first coefficient normalised to 1
        e = np.array([1, a, b])
        if not ((A @ e) % p).any():
            classes.append((S, (1, a, b)))
out_counts = []
for S, c in classes:
    v = np.zeros(n, dtype=np.int64); v[list(S)] = c
    out_counts.append(int(((H1 @ v) % p != 0).sum()))
oc = np.array(out_counts); logical = oc > 0
res = {"code": "[[99,22,3]]_11", "accepted_weight3_classes": len(classes), "logical_classes": int(logical.sum()),
       "outputs_histogram": {int(u): int((oc[logical] == u).sum()) for u in np.unique(oc[logical])},
       "leading_order_mean_wrong_outputs": float(oc[logical].mean()),
       "leading_order_frac_exactly5": float((oc[logical] == 5).mean()),
       "classes": [{"supp": list(map(int, S)), "coef": list(map(int, c)), "outputs": int(o)} for (S, c), o in zip(classes, oc)]}
json.dump(res, open(sys.argv[1], "w"), indent=1)
print({k: v for k, v in res.items() if k != "classes"})
