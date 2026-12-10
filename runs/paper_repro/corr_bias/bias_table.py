"""Table VIII: leading-order eps_out under biased / dephasing noise relative to the uniform model, from the complete
lists of weight-d logical classes: [[111,10,6]]_11 (w111.json, MITM) and [[1746,270,7]]_7 (stern7 merged list).
eps_out ~ sum_classes outputs(c) * sum_{s in F_p^*} prod_j w(s c_j) * eps^d  (P_acc and heavier terms dropped).
usage: python bias_table.py W111.json STERN1746.json OUT.json"""
import sys, json, math, numpy as np
def models(p, a0):
    u = np.full(p, 1 / (p - 1)); u[0] = 0; M = {"uniform": u}
    for b in (0.5, 0.9, 1.0):
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b / 2; w[p - a0] += b / 2; M[f"pair b={b}"] = w
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b; M[f"single b={b}"] = w
    w = np.array([0] + [1 / math.sin(math.pi * a / p) ** 2 for a in range(1, p)]); M["dephasing"] = w / w.sum()
    return M
def lead(classes, p, w):
    tot = 0.0
    for c in classes:
        cf = np.array(c["coef"]); tot += c["outputs"] * sum(np.prod(w[(s * cf) % p]) for s in range(1, p))
    return tot
def pm1(cf, p):
    cf = np.array(cf); return any(set(((cf * pow(int(s), -1, p)) % p).tolist()) <= {1, p - 1} for s in cf[:1])
res = {}
for lab, fn, key, p in (("[[111,10,6]]_11", sys.argv[1], "w6_classes", 11), ("[[1746,270,7]]_7", sys.argv[2], "classes", 7)):
    cl = [c for c in json.load(open(fn))[key] if c["outputs"] > 0]
    r = {"logical_classes": len(cl), "outputs_hist": {int(u): sum(c["outputs"] == u for c in cl) for u in sorted({c["outputs"] for c in cl})},
         "pm1_form_classes": sum(pm1(c["coef"], p) for c in cl), "ratios": {}}
    for a0 in range(1, (p - 1) // 2 + 1):
        M = models(p, a0); base = lead(cl, p, M["uniform"])
        r["ratios"][f"a0={a0}"] = {k: lead(cl, p, w) / base for k, w in M.items() if k != "uniform"}
    res[lab] = r
w = models(7, 1)["dephasing"]; res["dephasing_p7_weight_pm1_over_pm3"] = float(w[1] / w[3])
w = models(11, 1)["dephasing"]; res["dephasing_p11_weights"] = w[1:].tolist()
json.dump(res, open(sys.argv[3], "w"), indent=1); print(json.dumps(res, indent=1))
