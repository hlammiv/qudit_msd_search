"""Proven thresholds of the p = 7 sphere codes in Table I of the paper (tab:p7), stored for reproducibility.
Census-free: N_7 <= 6 C(b,7) + A_5 + A_6 + A_7(RM_7(20,4)) with b = 672 - k block columns, L_7 <= N_7, plus the proved
weight-8 and weight-9 bounds (qmsd.rigorous_curve.sphere_weight8/9_bound).  With census: from_census + the same heavier
bounds (w8_proved.upgrade).  Writes runs/weighted/sphere_thresholds.json."""
import json, math
from qmsd.rigorous_curve import RigorousBoundCurve, from_census, sphere_weight8_bound, sphere_weight9_bound, RM20_A567
out = {}
def heavier(b): return {8: (sphere_weight8_bound(b),) * 2, 9: (sphere_weight9_bound(b),) * 2}
for n, k in ((1745, 271), (1746, 270), (1751, 265), (1756, 260)):
    b = 672 - k; N7 = 6 * math.comb(b, 7) + RM20_A567
    c = RigorousBoundCurve(f"[[{n},{k},7]]_7", 7, n, k, 7, float(N7), N7, heavier=heavier(b))
    out[f"{n}_{k}_censusfree"] = {"b": b, "N7_bound": N7, "threshold": c.threshold_eps}
for path, b in (("runs/weighted/p7_m4_sphere_1746_270_7_census.json", 402), ("runs/weighted/p7_m4_sphere_1756_260_7_census.json", 412)):
    c = from_census(path); w = RigorousBoundCurve(c.name, c.p, c.n, c.k, c.d, c.L_d, c.A_d, heavier=heavier(b))
    out[c.name + "_census"] = {"b": b, "A_7": c.A_d, "L_7": c.L_d, "threshold": w.threshold_eps}
for k_, v in out.items(): print(k_, f"{100*v['threshold']:.4f}%")
json.dump(out, open("runs/weighted/sphere_thresholds.json", "w"), indent=1)
