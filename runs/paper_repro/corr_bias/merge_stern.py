"""Merge stern7 checkpoint/output files for one draw; compare with the exhaustive census (counts + per-output).
usage: python merge_stern.py DRAW OUT.json FILES..."""
import sys, json, numpy as np
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))  # repo root
draw, out, files = int(sys.argv[1]), sys.argv[2], sys.argv[3:]
found, iters, first = {}, 0, []
for f in files:
    z = json.load(open(f))
    if "found" in z:      # checkpoint format
        iters += z["iters"]; items = [(tuple(map(tuple, json.loads(k))), v) for k, v in z["found"].items()]
    else:
        iters += z["iters"]; items = [((tuple(c["supp"]), tuple(c["coef"])), {"iter": c["iter"], "outputs": c["outputs"]}) for c in z["classes"]]
    for k, v in items:
        found.setdefault(k, {"outputs": v["outputs"], "runs": 0}); found[k]["runs"] += 1
cl = [{"supp": list(a), "coef": list(b), **v} for (a, b), v in sorted(found.items())]
res = {"draw_seed": draw, "total_iterations": iters, "runs": len(files), "classes_found": len(cl),
       "classes_found_by_every_run": sum(c["runs"] == len(files) for c in cl), "outputs_hist": {}, "classes": cl}
for c in cl: res["outputs_hist"][c["outputs"]] = res["outputs_hist"].get(c["outputs"], 0) + 1
try:
    cen = json.load(open(f"{ROOT}/runs/certify/census7_k270_seed{draw}.json"))
    res["census_classes"] = cen["weight7_block_classes"]
    res["L7_from_list"] = sum(c["outputs"] for c in cl) * 6 / 270; res["L7_census"] = cen["L7_block_per_output_mean"]
except FileNotFoundError:
    pass
json.dump(res, open(out, "w"), indent=1); print({k: v for k, v in res.items() if k != "classes"})
