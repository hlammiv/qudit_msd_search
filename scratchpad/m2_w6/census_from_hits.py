"""Exact weight-6 census of an m=2 code from complete w6_bucket logs, and its proven threshold.
Every weight-6 kernel vector of G0 is a circuit (d = 6 and Z-stabilizers have weight >= 21), so it is found by
w6_bucket as a collision of two triples.  We rebuild each circuit from its HIT pair, dedupe by support, check it
against G0 and H1, and count A_6 = (#supports)(p-1) vectors and the per-output failing count L_6.
usage: census_from_hits.py LABEL G0.txt NBUCKETS LOG...   (LABEL picks runs/certify/mc_mats_LABEL.npz)"""
import sys, json, itertools, numpy as np, galois
from math import comb
sys.path.insert(0, ".")
from qmsd.rigorous_curve import RigorousBoundCurve
lab, g0f, NB = sys.argv[1], sys.argv[2], int(sys.argv[3])
z = np.load(f"runs/certify/mc_mats_{lab}.npz"); p = int(z["p"]); GF = galois.GF(p)
G0 = GF(z["G0"] % p); H1 = GF(z["H1"] % p); n = G0.shape[1]; k = H1.shape[0]
done = set(); hits = {}
for fn in sys.argv[4:]:
    for l in open(fn):
        t = l.split()
        if t and t[0] == "DONE": done.add(int(t[1]))
        if t and t[0] == "HIT": hits.setdefault((t[1], t[-1]), []).append(tuple(map(int, t[2:5])))
complete = len(done) == NB
supports = {}
for grp in hits.values():
    for A, B in itertools.combinations(set(grp), 2):
        U = sorted(set(A) | set(B))
        if len(U) != 6: raise SystemExit(f"collision of overlapping triples {A} {B}: weight <= 5 word, d < 6?")
        ns = G0[:, U].null_space()
        assert ns.shape[0] == 1
        v = ns[0]; assert all(int(x) for x in v)
        supports.setdefault(tuple(U), v)
fail = 0
for U, v in supports.items():
    e = GF.Zeros(n); e[list(U)] = v
    assert not (G0 @ e).any()
    s = H1 @ e; assert s.any(), "weight-6 kernel vector that is not logical"
    fail += int(np.count_nonzero(s))
A6 = len(supports) * (p - 1); L6 = fail * (p - 1) / k
c = RigorousBoundCurve(name=lab, p=p, n=n, k=k, d=6, L_d=L6, A_d=A6)
cf = RigorousBoundCurve(name=lab, p=p, n=n, k=k, d=6, L_d=comb(n, 6) * (p - 1), A_d=comb(n, 6) * (p - 1))
res = {"code": lab, "p": p, "n": n, "k": k, "buckets_done": len(done), "buckets": NB, "complete": complete,
       "weight6_supports": len(supports), "A_6": A6, "L_6_per_output": L6,
       "threshold_census": c.threshold_eps if complete else None, "threshold_census_free": cf.threshold_eps}
print(json.dumps(res, indent=1))
if complete: json.dump(res, open(f"runs/certify/w6_census_{lab}.json", "w"), indent=1)
