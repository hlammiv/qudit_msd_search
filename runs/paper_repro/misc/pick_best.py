"""Collect every in-loop certified set from the climbs and write the overall best (min exact A_5 with d>=5, full rank)
to best_215_28_5.json; also the set closest to (<=) 948 for reference."""
import json, glob
allc = []
for f in sorted(glob.glob("climb/climb_s*.json")):
    st = json.load(open(f))
    for c in st.get("certified", []):
        c = dict(c, run=f); allc.append(c)
ok = [c for c in allc if c["full_rank"] and all(c["weights_1to5"][str(w)] == 0 for w in range(1, 5))]
best = min(ok, key=lambda c: c["weights_1to5"]["5"])
near = max([c for c in ok if c["weights_1to5"]["5"] <= 948], key=lambda c: c["weights_1to5"]["5"])
json.dump({"S_1indexed": best["S_1indexed"], "A5_in_loop": best["weights_1to5"]["5"], "from": best["run"], "step": best["step"]},
          open("best_215_28_5.json", "w"), indent=1)
json.dump({"S_1indexed": near["S_1indexed"], "A5_in_loop": near["weights_1to5"]["5"], "from": near["run"], "step": near["step"]},
          open("near948_215_28_5.json", "w"), indent=1)
print(len(allc), "certified states;", "best", best["weights_1to5"]["5"], best["run"], "| largest <=948:", near["weights_1to5"]["5"])
print(sorted(c["weights_1to5"]["5"] for c in ok))
