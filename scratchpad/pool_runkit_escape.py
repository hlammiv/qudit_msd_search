"""Same pooling as scratchpad/pool_corr.py, for the merged run-kit escape records (one record per p; the last line of each file):
error per input at cut c,c of the syndrome gap, 90% UL, attempts per kept, plain and correlated rules.
    python -I scratchpad/pool_runkit_escape.py runs/surface/runkit_20261211/escape_corr_p5e-4.jsonl ..."""
import json, sys
from scipy.stats import chi2
up = lambda k: chi2.ppf(0.9, 2 * k + 2) / 2
for fn in sys.argv[1:]:
    r = json.loads(open(fn).readlines()[-1])
    w = (r["accepted"] - r["nontrivial"]) / r["n_clean"]
    print(f"== p={r['p']:g}  shots {r['shots']}  accepted {r['accepted']}  nontrivial {r['nontrivial']}  clean {r['n_clean']}  w {w:.4f}")
    for rule in ("rules_syndrome_gap", "corr_rules_syndrome_gap"):
        print(" ", rule)
        for c in range(0, 16):
            v = r[rule].get(f"none:{c},{c}")
            if not v or v["kept_clean"] == 0: continue
            n = v["kept_res"] + w * v["kept_clean"]; F = v["fails_res"] + w * v["fails_clean"]
            print(f"    cut {c:2d}  err {F/n:.2e} ({v['fails_res']}+{v['fails_clean']})  UL90 {(up(v['fails_res']) + w*up(v['fails_clean']))/n:.2e}  att/kept {r['shots']/n:6.1f}")
