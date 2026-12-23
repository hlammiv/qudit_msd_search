"""Proven thresholds of the punctured RM_p(r,2) codes in the sampling table.
[[296,65,6]]_19: exact weight-6 census (runs/paper_repro/corr_bias/w6_296/bias296.json, 381 buckets) ->
  runs/certify/w6_census_296_19.json in the schema of w6_census_{424_23,666_29}.json.
[[766,195,7]]_31: no weight-7 census; census-free bound L_7 = A_7 = C(n,7)(p-1) (every weight-7 vector
  counted as failing) -> runs/certify/w7_censusfree_766_31.json.
usage (repo root): PYTHONPATH=. python3 runs/paper_repro/misc/m2_thresholds.py"""
import json
from math import comb
from qmsd.rigorous_curve import RigorousBoundCurve as R

def thr(n, k, d, p, L, A):
    return R(f"[[{n},{k},{d}]]_{p}", p, n, k, d, float(L), int(A)).threshold_eps

s = json.load(open("runs/paper_repro/corr_bias/w6_296/bias296.json"))["summary"]
n, k, d, p = 296, 65, 6, 19
out = {"code": "296_19", "p": p, "n": n, "k": k, "buckets_done": p * p + p + 1, "buckets": p * p + p + 1,
       "complete": True, "weight6_supports": s["logical_classes"], "A_6": s["A_6"], "L_6_per_output": s["L_6_per_output"],
       "threshold_census": thr(n, k, d, p, s["L_6_per_output"], s["A_6"]),
       "threshold_census_free": thr(n, k, d, p, comb(n, d) * (p - 1), comb(n, d) * (p - 1)),
       "source": "runs/paper_repro/corr_bias/w6_296/"}
json.dump(out, open("runs/certify/w6_census_296_19.json", "w"), indent=1); print(out)
n, k, d, p = 766, 195, 7, 31
B = comb(n, d) * (p - 1)
out = {"code": "766_31", "p": p, "n": n, "k": k, "d": d, "census": None, "L_7_bound": B, "A_7_bound": B,
       "threshold_census_free": thr(n, k, d, p, B, B),
       "distance": "d = 7: scratchpad/p31_distance/ (no weight 6, weight-7 witness), catalog imported-p31-n766-k195-8cc6fbf9e4da"}
json.dump(out, open("runs/certify/w7_censusfree_766_31.json", "w"), indent=1); print(out)
