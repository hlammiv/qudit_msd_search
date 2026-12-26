"""Pool the one-sided MC seeds of [[592,94,8]]_7 (checkpoints *.ckpt.json; same fields as runs/paper_repro/mc/summary.json).
usage: python3 pool.py EPS CKPT.json...  ->  summary.json next to this script"""
import sys, os, json, math
eps = float(sys.argv[1]); n = 592; per = []
for f in sys.argv[2:]:
    st = json.load(open(f)); per.append({"seed": st["seed"], "shots": st["done"], "accepted": st["acc"],
                                         "accepted_nonzero_error": st["acc_nonzero"], "failed_blocks": st["blk"], "failed_outputs": st["hits"]})
S = sum(x["shots"] for x in per); N = sum(x["accepted"] for x in per); F = sum(x["failed_blocks"] for x in per)
exp = S * (1 - eps) ** n
res = {"code": "[[592,94,8]]_7 (paired cap, Y = runs/weighted/grow_Y47_a.json)", "eps": eps, "per_seed": per, "shots": S, "accepted": N,
       "failed_blocks": F, "failed_outputs": sum(x["failed_outputs"] for x in per),
       "accepted_nonzero_error": sum(x["accepted_nonzero_error"] for x in per),
       "expected_accepted_(1-eps)^n": exp, "pull": (N - exp) / math.sqrt(exp),
       "rule_of_three_95": (3 / N if N and not F else None),
       "exact_95_upper_zero_fail": (1 - 0.05 ** (1 / N) if N and not F else None),
       "purifies_at_95": bool(N and not F and 3 / N < eps)}
print(json.dumps(res, indent=1)); json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary.json"), "w"), indent=1)
