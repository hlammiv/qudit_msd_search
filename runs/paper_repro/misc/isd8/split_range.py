"""Spread of the weight-8 class estimate over splits, and the recapture fraction against capture count.
Same two sets of 28 Stern searches and the same reduction to classes as pool_two_searches.py:
  set 1: out/s1001..s1014, s2001..s2014 (class-block columns);  set 2: runs/stern_p7_w8/stern_w8_seed{1..28}.json.
For each set alone the 28 searches are split 14/14 (the fixed split by seed order and 200 random splits, rng seed 1)
and the Lincoln-Petersen estimate n_a n_b / m is formed; "between_sets" is the estimate from set 1 against set 2.
"recapture_fraction" gives, for the classes one set found in exactly j of its 28 searches (6 = six or more), the
fraction that the other set also found; a constant fraction means the classes are caught with equal probability.
"range_central_values" (7,675 to 7,934) is the range the paper quotes as "about 7,700 to 8,000"; single random
splits scatter by a further 50 to 60 around their means ("range_single_splits").
usage: split_range.py OUTDIR SET2DIR  -> split_range.json"""
import sys, json, glob, re
import numpy as np
outdir, set2dir = sys.argv[1], sys.argv[2]
z = np.load("../block1746.npz"); p = int(z["p"]); col = {int(c): j for j, c in enumerate(z["class_cols"])}
def canon(supp, coef):
    pairs = sorted(zip(supp, coef)); inv = pow(pairs[0][1] % p, p - 2, p)
    return tuple((s, c * inv % p) for s, c in pairs)
runs1 = []
for f in sorted(glob.glob(f"{outdir}/s[12]0[01][0-9].json")):
    runs1.append({canon(map(int, k.split("|")[0].split(",")), map(int, k.split("|")[1].split(",")))
                  for k, wt in json.load(open(f))["words"].items() if wt == 8})
files2 = sorted(glob.glob(f"{set2dir}/stern_w8_seed*.json"), key=lambda f: int(re.findall(r"seed(\d+)", f)[0]))
runs2 = [{canon([col[s] for s in supp], coef) for supp, coef in json.load(open(f)) if len(supp) == 8} for f in files2]
assert len(runs1) == len(runs2) == 28
def lp(a, b): return len(a) * len(b) / len(a & b)
def union(runs, idx): return set().union(*(runs[i] for i in idx))
def splits(runs, rng):
    fixed = lp(union(runs, range(14)), union(runs, range(14, 28))); est = []
    for _ in range(200):
        perm = rng.permutation(28); est.append(lp(union(runs, perm[:14]), union(runs, perm[14:])))
    return {"fixed_split_first14_last14": fixed, "random_splits": 200, "min": min(est), "max": max(est),
            "mean": float(np.mean(est)), "sd": float(np.std(est))}
def recapture(runs, other):
    cnt = {}
    for r in runs:
        for w in r: cnt[w] = cnt.get(w, 0) + 1
    out = {}
    for j in range(1, 7):
        ws = [w for w, c in cnt.items() if (c == j if j < 6 else c >= 6)]
        out[str(j) if j < 6 else "6+"] = {"classes": len(ws), "also_in_other_set": sum(w in other for w in ws) / len(ws)}
    return out
rng = np.random.default_rng(1); U1, U2 = union(runs1, range(28)), union(runs2, range(28))
out = {"n1": len(U1), "n2": len(U2), "m": len(U1 & U2), "between_sets": lp(U1, U2),
       "set1_alone": splits(runs1, rng), "set2_alone": splits(runs2, rng),
       "recapture_fraction": {"set1_classes_found_by_set2": recapture(runs1, U2),
                              "set2_classes_found_by_set1": recapture(runs2, U1)}}
vals = [out["between_sets"]] + [out[s][k] for s in ("set1_alone", "set2_alone") for k in ("fixed_split_first14_last14", "min", "max")]
out["range_single_splits"] = [min(vals), max(vals)]
e = json.load(open("incidence_estimators.json"))        # estimators from the capture counts of set 1
out["central_values"] = {"between_sets": out["between_sets"], "set1_fixed_split": out["set1_alone"]["fixed_split_first14_last14"],
    "set1_random_split_mean": out["set1_alone"]["mean"], "set1_M0": e["M0_MLE"], "set1_Chao2": e["Chao2"],
    "set2_fixed_split": out["set2_alone"]["fixed_split_first14_last14"], "set2_random_split_mean": out["set2_alone"]["mean"]}
out["range_central_values"] = [min(out["central_values"].values()), max(out["central_values"].values())]
print(json.dumps(out, indent=1)); json.dump(out, open("split_range.json", "w"), indent=1)
