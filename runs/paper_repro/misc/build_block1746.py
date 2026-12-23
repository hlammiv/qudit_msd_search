"""Class block (402 cols) of [[1746,270,7]]_7 (k=270, seed 19), as in scratchpad/routes/isd/build_instances.py."""
import json, numpy as np, glob
from qmsd.weighted import weighted_support, quadric, class_points
from qmsd.structured_ad import _rank
from qmsd.triorthogonal import shorten_matrix
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))  # repo root
p, m, r = 7, 4, 7
rec = None
for f in glob.glob(ROOT + "/runs/weighted/plane_sweep/plane_sweep_k*.jsonl"):
    for l in open(f):
        if not l.strip(): continue
        rr = json.loads(l)
        if rr["k"] == 270 and rr["seed"] == 19 and "cols_in_X" in rr: rec = rr
cols = rec["cols_in_X"]
g = quadric(p, m, (1, 1, 1, 1)); GX, X, mu = weighted_support(p, m, g, r)
cset = set(class_points(mu, p, 1))
G0 = np.asarray(shorten_matrix(GX, cols, p), dtype=np.int64) % p
keep = [l for l in range(GX.shape[1]) if l not in set(cols)]
n = G0.shape[1]
is_class = np.array([keep[j] in cset for j in range(n)])
C = np.nonzero(is_class)[0]
Gc = np.ascontiguousarray(G0[:, C]); Gc = Gc[[t for t in range(Gc.shape[0]) if Gc[t].any()]]
rk = _rank(Gc.copy(), p)
# cross-check against the stored MC matrices
z = np.load(ROOT + "/runs/certify/mc_mats_1746.npz")
print("n_full", n, "G0", G0.shape, "rank G0", _rank(G0.copy(), p), "mc G0", z["G0"].shape, "block", Gc.shape, "rank", rk)
np.savez_compressed("block1746.npz", H=Gc, p=p, rank=rk, class_cols=C, n_full=n)
