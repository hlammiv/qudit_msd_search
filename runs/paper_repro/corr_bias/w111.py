"""[[111,10,6]]_11: all accepted weight-6 classes by MITM (3 lowest + 3 highest positions), their output counts;
+-1-pattern classes at weights 6..8 and equal-coefficient classes at weight 9.  usage: python w111.py OUT.json"""
import sys, json, time, numpy as np
from common import mats
from mitm import mitm
p = 11; G0, H1 = mats("111"); G0 %= p; H1 %= p; n = G0.shape[1]; res = {}
log = lambda s: print(s, flush=True)
def summarize(W):
    outs = [int(((H1[:, list(s)] @ np.array(c)) % p != 0).sum()) for s, c in W]
    return outs
t = time.time(); W6 = mitm(G0, p, 6, "full", log=log); o6 = summarize(W6)
res["w6_full"] = {"accepted_classes": len(W6), "logical_classes": int(sum(o > 0 for o in o6)),
                  "outputs_hist": {int(u): o6.count(u) for u in sorted(set(o6))}, "sec": round(time.time() - t)}
res["w6_classes"] = [{"supp": list(s), "coef": list(c), "outputs": o} for (s, c), o in zip(W6, o6)]
log(str({k: v for k, v in res["w6_full"].items()}))
for w, mode in ((6, "pm1"), (7, "pm1"), (8, "pm1"), (9, "equal")):
    t = time.time(); W = mitm(G0, p, w, mode, log=log); o = summarize(W)
    res[f"w{w}_{mode}"] = {"accepted_classes": len(W), "logical_classes": int(sum(x > 0 for x in o)),
                           "outputs_hist": {int(u): o.count(u) for u in sorted(set(o))}, "sec": round(time.time() - t),
                           "classes": [{"supp": list(s), "coef": list(c), "outputs": x} for (s, c), x in zip(W, o)]}
    log(f"w{w} {mode}: {len(W)} accepted, {res[f'w{w}_{mode}']['logical_classes']} logical ({time.time()-t:.0f}s)")
    json.dump(res, open(sys.argv[1], "w"), indent=1)
json.dump(res, open(sys.argv[1], "w"), indent=1)
