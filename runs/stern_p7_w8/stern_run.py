import sys, os, json, argparse
ap = argparse.ArgumentParser()
ap.add_argument("--repo", default=os.path.expanduser("~/qudit_msd_search"))
ap.add_argument("--id", default="imported-p7-n1746-k270-c93a88f0735a")
ap.add_argument("--w", type=int, default=8)
ap.add_argument("--a", type=int, default=2)
ap.add_argument("--l", type=int, default=8)
ap.add_argument("--trials", type=int, default=100000)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--out", default="stern_w8_seed1.json")
a = ap.parse_args()
sys.path.insert(0, a.repo); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from qmsd.results import load_result_catalog
from qmsd.performance import record_matrices
from stern_p import run
rec = next(r for r in load_result_catalog() if r.artifact_id == a.id)
G0, H1 = record_matrices(rec); G0 = np.asarray(G0, dtype=np.int64)
print("code", a.id, "G0", G0.shape, "p", rec.p, flush=True)
run(G0, rec.p, a.w, a.a, a.l, a.trials, a.seed, save=a.out, every=10)
