"""Correlated (or base) escape error with residual frames pooled over seeds and the clean rate from one long-clean seed.
p = sum fails_res / sum n_i + w4 fails_clean4 / n4, n_i = kept_res + w_i kept_clean (each replica's weighted kept),
90% UL = Poisson90(sum fails_res) / sum n_i + w4 Poisson90(fails_clean4) / n4; attempts per kept = sum shots / sum n_i.
python -I scratchpad/pool_corr_res.py rule clean_file:seed res_file:seed[,..] [res_file:seed ..]"""
import json, sys
from scipy.stats import chi2
up = lambda k: chi2.ppf(0.9, 2 * k + 2) / 2
rule = sys.argv[1]
def get(spec):
    f, ss = spec.split(":"); ss = {int(s) for s in ss.split(",")}
    return [r for r in map(json.loads, open(f)) if r.get("seed_off") in ss and r["p"] == 1e-3 and rule in r]
C = get(sys.argv[2])[0]; R = [r for s in sys.argv[2:] for r in get(s)]
print(rule, "clean seed", C["seed_off"], C["n_clean"], "| residual seeds", [r["seed_off"] for r in R])
for c in range(0, 14):
    k = f"none:{c},{c}"
    N = FR = shots = 0
    for r in R:
        v = r[rule][k]; w = (r["accepted"] - r["nontrivial"]) / r["n_clean"]
        N += v["kept_res"] + w * v["kept_clean"]; FR += v["fails_res"]; shots += r["shots"]
    v = C[rule][k]; w4 = (C["accepted"] - C["nontrivial"]) / C["n_clean"]; n4 = v["kept_res"] + w4 * v["kept_clean"]
    pc = w4 * v["fails_clean"] / n4
    print(f"cut {c:2d}  err {FR/N + pc:.2e} (res {FR} + clean {v['fails_clean']})  UL90 {up(FR)/N + w4*up(v['fails_clean'])/n4:.2e}  att/kept {shots/N:6.1f}")
