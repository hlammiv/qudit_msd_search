"""Weight-6 classes of [[296,65,6]]_19 from complete w6_bucket logs (circuits), with coefficient vectors and
outputs flipped; then Table bias ratios exactly as runs/paper_repro/corr_bias/bias_table.py."""
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../../.."))  # repo root
import sys, json, itertools, numpy as np, galois, glob, math
sys.path.insert(0, ROOT + "/runs/paper_repro/corr_bias")
W = sys.argv[1]
z = np.load(ROOT + "/runs/paper_repro/mc/work/runs/certify/mc_mats_296_19.npz")
p = int(z["p"]); GF = galois.GF(p); H1 = GF(z["H1"] % p); n = H1.shape[1]; k = H1.shape[0]
rows = open(f"{W}/p19_k65_G0.txt").read().split("\n")[1:]
G0 = GF(np.array([list(map(int, r.split())) for r in rows if r.strip()]))
assert G0.shape[1] == n
# consistency: G0 from export_g0 vs npz G0 span the same row space
Z = GF(z["G0"] % p); assert np.linalg.matrix_rank(np.vstack([G0, Z])) == np.linalg.matrix_rank(G0) == np.linalg.matrix_rank(Z)
done = set(); hits = {}
for fn in glob.glob(f"{W}/logs/run_*.log"):
    for l in open(fn):
        t = l.split()
        if t and t[0] == "DONE": done.add(int(t[1]))
        if t and t[0] == "HIT": hits.setdefault((t[1], t[-1]), []).append(tuple(map(int, t[2:5])))
assert len(done) == p * p + p + 1, len(done)
sup = {}
for grp in hits.values():
    for A, B in itertools.combinations(set(grp), 2):
        U = sorted(set(A) | set(B))
        if len(U) != 6: raise SystemExit("overlap -> weight<=5")
        if tuple(U) in sup: continue
        ns = G0[:, U].null_space(); assert ns.shape[0] == 1
        v = ns[0]; assert all(int(x) for x in v); sup[tuple(U)] = v
classes = []
for U, v in sup.items():
    e = GF.Zeros(n); e[list(U)] = v; assert not (G0 @ e).any()
    o = int(np.count_nonzero(H1 @ e)); classes.append({"support": list(U), "coef": [int(x) for x in v], "outputs": o})
log = [c for c in classes if c["outputs"] > 0]
print("supports", len(classes), "logical", len(log), "nonlogical", len(classes) - len(log))
from collections import Counter; print("outputs hist", sorted(Counter(c["outputs"] for c in log).items()))
def models(p, a0):
    u = np.full(p, 1 / (p - 1)); u[0] = 0; M = {"uniform": u}
    for b in (0.5, 0.9, 1.0):
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b / 2; w[p - a0] += b / 2; M[f"pair b={b}"] = w
        w = np.full(p, (1 - b) / (p - 1)); w[0] = 0; w[a0] += b; M[f"single b={b}"] = w
    w = np.array([0] + [1 / math.sin(math.pi * a / p) ** 2 for a in range(1, p)]); M["dephasing"] = w / w.sum()
    return M
def lead(cl, p, w):
    return sum(c["outputs"] * sum(np.prod(w[(s * np.array(c["coef"])) % p]) for s in range(1, p)) for c in cl)
def pm1(cf, p):
    cf = np.array(cf); return set(((cf * pow(int(cf[0]), -1, p)) % p).tolist()) <= {1, p - 1}
res = {"logical_classes": len(log), "A_6": len(classes) * (p - 1), "L_6_per_output": sum(c["outputs"] for c in log) * (p - 1) / k,
       "pm1_form_classes": sum(pm1(c["coef"], p) for c in log), "ratios": {}}
for a0 in range(1, (p - 1) // 2 + 1):
    M = models(p, a0); base = lead(log, p, M["uniform"])
    res["ratios"][f"a0={a0}"] = {kk: lead(log, p, w) / base for kk, w in M.items() if kk != "uniform"}
for a0 in (1, 2, 5, 9): print(a0, {kk: round(v, 4) for kk, v in res["ratios"][f"a0={a0}"].items()})
json.dump({"summary": res, "classes": classes}, open(f"{W}/bias296.json", "w"))
print({kk: v for kk, v in res.items() if kk != "ratios"})
