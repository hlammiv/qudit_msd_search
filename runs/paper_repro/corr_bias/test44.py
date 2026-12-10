"""Tests of mitm.py on the ten [[44,5,3]]_7 catalog codes: weight-4 logical classes (paper: 1973) and the
+-1 search at weights 3, 4, 5 against brute force.  usage: python test44.py OUT.json"""
import sys, json, itertools, time, numpy as np
from common import mats, ids_44
from mitm import mitm
p = 7; res = {}
def brute(G0, w, vals):
    n = G0.shape[1]; S = np.array(list(itertools.combinations(range(n), w)))
    found = set()
    for c in itertools.product(vals, repeat=w - 1):
        coef = np.array((1,) + c)
        syn = np.einsum("rsw,w->sr", G0[:, S], coef) % p
        for s in np.flatnonzero(~syn.any(axis=1)): found.add((tuple(int(x) for x in S[s]), tuple(int(x) for x in coef)))
    return found
for aid in ids_44():
    G0, H1 = mats(aid); G0 %= p; H1 %= p; t = time.time()
    W = mitm(G0, p, 4, "full")
    logical = [1 for s, c in W if ((H1[:, list(s)] @ np.array(c)) % p).any()]
    res[aid] = {"accepted_w4_classes": len(W), "logical_w4_classes": len(logical), "sec": round(time.time() - t, 1)}
    print(aid, res[aid], flush=True)
aid = [a for a in res if res[a]["logical_w4_classes"] == 1973]
res["codes_with_1973"] = aid
a0 = aid[0] if aid else ids_44()[0]; G0, H1 = mats(a0); G0 %= p
res["brute_full_w4_matches"] = (set(mitm(G0, p, 4, "full")) == brute(G0, 4, range(1, p)))
for w in (3, 4, 5):
    M = set(mitm(G0, p, w, "pm1")); Bf = brute(G0, w, [1, p - 1])
    res[f"pm1_w{w}"] = {"mitm": len(M), "brute": len(Bf), "equal": M == Bf}
print({k: v for k, v in res.items() if not k.startswith("imported")})
json.dump(res, open(sys.argv[1], "w"), indent=1)
