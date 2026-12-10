"""levelset_cost.py (census-free Singleton bound at every weight) on the grid 1e-3 -> 1e-30, 1e-60, one code.
L_d is passed as an mpmath number so C(n,d)(p-1) does not overflow a float.  usage: ls_all.py P OUT.json"""
import sys, json, mpmath
from math import comb
from qmsd.objective import standard_library
from qmsd.protocol import CodeCurve, best_protocol
from qmsd.rs_family import rs_profile, rs_parameters, r_max_rs
from qmsd.rigorous_curve import RigorousBoundCurve, rigorous_saving
C = {11: (13332, 1309, 22), 13: (26287, 2274, 25), 17: (78455, 5066, 68), 19: (123284, 7037, 72),
     23: (267467, 12374, 138), 29: (682660, 24621, 232), 31: (893420, 30101, 248)}
p = int(sys.argv[1]); n, k, d = C[p]; name = f"[[{n},{k},{d}]]_{p}"
base = standard_library(p)
for kk in range(1, r_max_rs(p) + 1):
    nn, _, dd = rs_parameters(p, kk)
    if dd >= 2: base.append(CodeCurve(f"[[{nn},{kk},{dd}]]_{p} RS", p, nn, kk, rs_profile(p, kk)))
A = comb(n, d) * (p - 1)
Ld = float(A) if A < 10**300 else mpmath.mpf(A)
c = RigorousBoundCurve(name, p, n, k, d, L_d=Ld, A_d=A)
res = rigorous_saving(c, base, grid=((1e-3, 1e-30), (1e-3, 1e-60)))
rows = [{kk: (str(v) if not isinstance(v, (int, float, str, list, type(None))) else v) for kk, v in r.items()} for r in res["rows"]]
for r in rows: print(name, r["eps0"], r["target"], "base", r["base"], "proved", r["saving_proved"], r["protocol_proved"], flush=True)
json.dump({"code": name, "threshold_rigorous": c.threshold_eps, "rows": rows}, open(sys.argv[2], "w"), indent=1)
print("threshold", c.threshold_eps)
