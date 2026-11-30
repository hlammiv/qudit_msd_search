"""Pool d=4 priors closed-window escape replicas (syndrome gap, cut c,c): error per input = (fails_res + w fails_clean) / (kept_res
+ w kept_clean) summed over replicas, 90% UL = residual + clean Poisson 90% limits added (clean scaled by the kept-weighted w),
attempts per kept = cultivation shots / weighted kept.  python -I scratchpad/pool_corr.py rule file:seed[,seed..] [file:seed..]
(rule = rules_syndrome_gap | corr_rules_syndrome_gap)"""
import json, sys
from scipy.stats import chi2
rule = sys.argv[1]; sel = []
for spec in sys.argv[2:]:
    f, seeds = spec.split(":"); seeds = {int(s) for s in seeds.split(",")}
    for l in open(f):
        r = json.loads(l)
        if r.get("seed_off") in seeds and r.get("priors", "").endswith("priors_d4_s0.npz") and r["p"] == 1e-3 and rule in r:
            sel.append(r)
print(rule, len(sel), "replicas, seeds", [r["seed_off"] for r in sel], "clean", sum(r["n_clean"] for r in sel))
up = lambda k: chi2.ppf(0.9, 2 * k + 2) / 2
for c in range(0, 16):
    k = f"none:{c},{c}"
    if any(k not in r[rule] for r in sel): continue
    n = F = wk = 0.0; kr = fr = kc = fc = 0; shots = 0
    for r in sel:
        v = r[rule][k]; w = (r["accepted"] - r["nontrivial"]) / r["n_clean"]
        n += v["kept_res"] + w * v["kept_clean"]; F += v["fails_res"] + w * v["fails_clean"]; wk += w * v["kept_clean"]
        kr += v["kept_res"]; fr += v["fails_res"]; kc += v["kept_clean"]; fc += v["fails_clean"]; shots += r["shots"]
    if kc == 0: continue
    wbar = wk / kc
    print(f"cut {c:2d}  err {F/n:.2e} ({fr}+{fc})  UL90 {(up(fr) + wbar * up(fc)) / n:.2e}  att/kept {shots/n:6.1f}")
