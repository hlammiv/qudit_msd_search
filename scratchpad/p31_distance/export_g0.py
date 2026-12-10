"""Export G0 (shortened generator, X-checks) and Gp (punctured generator) of a certified m=2 code record
as plain text for the C weight-6 certifier.  usage: export_g0.py RECORD.jsonl OUTPREFIX"""
import sys, json, numpy as np
from qmsd.reedmuller import rm_generator
from qmsd.triorthogonal import build_triorthogonal_code
r = [json.loads(l) for l in open(sys.argv[1]) if l.strip()][0]
p, rr, cols = r["p"], r["r"], r["puncture_columns_1indexed"]
G = np.asarray(rm_generator(rr, 2, p), dtype=np.int64) % p
C = build_triorthogonal_code(p, 2, rr, cols, G=G)
G0 = np.asarray(C["G0"], dtype=np.int64) % p; Gp = np.asarray(C["Gp"], dtype=np.int64) % p
assert C["full_rank"]
print("p", p, "r", rr, "k", len(cols), "G0", G0.shape, "Gp", Gp.shape)
for name, M in (("G0", G0), ("Gp", Gp)):
    with open(f"{sys.argv[2]}_{name}.txt", "w") as f:
        f.write(f"{p} {M.shape[0]} {M.shape[1]}\n")
        for row in M: f.write(" ".join(map(str, row)) + "\n")
