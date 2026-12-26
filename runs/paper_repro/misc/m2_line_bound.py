"""Line bound d <= r + 2 - L for the punctured RM_p(r,2) codes of the paper's tab:m2.
L = largest number of outputs on an affine line of F_p^2, recomputed here from the stored output sets;
r = floor((2(p-1)-1)/3).  On a line RM_p(r,2) restricts to the Reed-Solomon code of dimension r+1, whose dual is MDS
with minimum weight r+2, so a dual word on the fullest line gives a logical operator of weight r+2-L.
Run from the repo root:  PYTHONPATH=. python3 runs/paper_repro/misc/m2_line_bound.py"""
import json, os, numpy as np
from qmsd.reedmuller import points
HERE = os.path.dirname(os.path.abspath(__file__))
def first_seed0(path):
    for l in open(path):
        j = json.loads(l)
        if j["seed"] == 0: return j["puncture_columns_1indexed"]
def bundle(path):
    c = json.load(open(path))["codes"][0]
    return c["puncture_columns_1indexed"] if "puncture_columns_1indexed" in c else [i + 1 for i in c["puncture_columns"]]
ROWS = [(17, 237, 52, 6, "p17_d6_code.json", lambda f: json.load(open(f))["puncture_columns_1indexed"]),
        (19, 293, 68, 5, "p19_lock.json", lambda f: json.load(open(f))["puncture_columns_1indexed"]),
        (19, 296, 65, 6, "runs/m2_line_sweep/p19_k65.jsonl", first_seed0),
        (23, 424, 105, 6, "runs/m2_line_sweep/local/p23_k105_bundle.json", bundle),
        (29, 666, 175, 6, "runs/certify/p29_k175_bundle.json", bundle),
        (31, 766, 195, 7, "runs/certify/p31_k195_bundle.json", bundle)]
out = []
for p, n, k, d, src, load in ROWS:
    cols = [c - 1 for c in load(src)]; assert len(cols) == k and len(set(cols)) == k and n == p * p - k
    P = np.asarray(points(2, p), dtype=np.int64); S = P[cols]
    counts = []
    for a in range(p):
        counts += list(np.bincount((S[:, 0] + a * S[:, 1]) % p, minlength=p))
    counts += list(np.bincount(S[:, 1], minlength=p))
    L = int(max(counts)); r = (2 * (p - 1) - 1) // 3
    row = {"code": f"[[{n},{k},{d}]]_{p}", "p": p, "r": r, "L": L, "lines_with_L": int(sum(c == L for c in counts)),
           "line_bound": r + 2 - L, "d": d, "reaches_bound": r + 2 - L == d, "checks": (r + 1) * (r + 2) // 2 - k, "source": src}
    assert row["reaches_bound"], row
    out.append(row); print(row)
json.dump({"rows": out}, open(os.path.join(HERE, "m2_line_bound.json"), "w"), indent=1)
