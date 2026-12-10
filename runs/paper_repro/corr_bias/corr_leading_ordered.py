"""Which weight-3 classes of [[99,22,3]]_11 can make [[10,1,4]]_11 accept and fail when the 10 chosen outputs are
placed in RANDOM order (vs index order in corr_leading.py)?  For 5-output classes: exact over all placements of
4 or 5 of the wrong outputs into the 10 slots.  usage: python corr_leading_ordered.py corr_w3.json OUT.json"""
import sys, json, itertools, numpy as np
from common import mats
p = 11; G1, H1 = mats("99"); G2, H2 = mats("10"); H1 %= p; G2 %= p; H2 %= p
cl = json.load(open(sys.argv[1]))["classes"]; out = []
for c in cl:
    if c["outputs"] != 5: continue
    e = np.zeros(99, dtype=np.int64); e[c["supp"]] = c["coef"]; r = (H1 @ e) % p; vals = r[r != 0]
    ok = False
    for m in (4, 5):
        for sub in itertools.combinations(range(5), m):
            P = np.array(list(itertools.permutations(range(10), m)))
            X = np.zeros((len(P), 10), dtype=np.int64); X[np.arange(len(P))[:, None], P] = vals[list(sub)]
            acc = ~np.any((X @ G2.T) % p, axis=1); fail = acc & np.any((X @ H2.T) % p, axis=1)
            if fail.any(): ok = True; break
        if ok: break
    out.append(ok)
res = {"five_output_classes": len(out), "can_contribute_random_order": int(sum(out))}
json.dump(res, open(sys.argv[2], "w"), indent=1); print(res)
