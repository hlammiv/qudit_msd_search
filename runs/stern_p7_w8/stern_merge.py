import sys, os, glob, json, argparse
ap = argparse.ArgumentParser()
ap.add_argument("--repo", default=os.path.expanduser("~/qudit_msd_search"))
ap.add_argument("--id", default="imported-p7-n1746-k270-c93a88f0735a")
ap.add_argument("--pattern", default="stern_w8_seed*.json")
a = ap.parse_args(); sys.path.insert(0, a.repo)
import numpy as np
from qmsd.results import load_result_catalog
from qmsd.performance import record_matrices
rec = next(r for r in load_result_catalog() if r.artifact_id == a.id); p = rec.p
G0, H1 = record_matrices(rec); H1 = np.asarray(H1, dtype=np.int64) % p; n = H1.shape[1]; k = H1.shape[0]
words = {}
for f in glob.glob(a.pattern):
    for c, v in json.load(open(f)): words[(tuple(c), tuple(v))] = 1
by = {}
for (c, v) in words:
    by.setdefault(len(c), []).append((c, v))
print("distinct classes found by weight", {w: len(x) for w, x in sorted(by.items())})
for w, x in sorted(by.items()):
    touched = []
    for c, v in x:
        e = np.zeros(n, dtype=np.int64); e[list(c)] = v
        touched.append(int(((H1 @ e) % p != 0).sum()))
    A = len(x); L = sum(touched) / k
    print(f"weight {w}  A_w classes {A}  L_w per output {L:.2f}  fraction of outputs touched {sum(touched)/(A*k):.3f}")
