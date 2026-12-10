"""Lincoln-Petersen / Chapman estimate of the number of projective weight-8 words of the class block of
[[1746,270,7]]_7 from two independent sets of 14 Stern searches (set A seeds 1001-1014, set B 2001-2014).
usage: capture_recapture.py OUTDIR  -> prints and writes capture_recapture.json"""
import sys, json, glob, math
d = sys.argv[1]
def load(seeds):
    w7, w8, iters = set(), set(), 0
    for s in seeds:
        st = json.load(open(f"{d}/s{s}.json")); iters += st["iters_done"]
        for k, w in st["words"].items():
            (w7 if w == 7 else w8 if w == 8 else set()).add(k)
            assert w >= 7, ("weight < 7 word found", k)
    return w7, w8, iters
A7, A8, iA = load(range(1001, 1015)); B7, B8, iB = load(range(2001, 2015))
n1, n2, m = len(A8), len(B8), len(A8 & B8)
N = n1 * n2 / m
var = n1 * n2 * (n1 - m) * (n2 - m) / m ** 3                     # Lincoln-Petersen variance (Seber)
Nc = (n1 + 1) * (n2 + 1) / (m + 1) - 1                            # Chapman
varc = (n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2))
out = {"iterations_per_set": [iA, iB], "w7_classes": [len(A7), len(B7), len(A7 | B7), len(A7 & B7)],
       "n1": n1, "n2": n2, "m": m, "N8_LP": N, "N8_LP_sd": math.sqrt(var), "N8_Chapman": Nc,
       "N8_Chapman_sd": math.sqrt(varc), "distinct_w8": len(A8 | B8),
       "law_E8": math.comb(402, 8) * 6 ** 7 / 7 ** 21}
print(json.dumps(out, indent=1)); json.dump(out, open("capture_recapture.json", "w"), indent=1)
