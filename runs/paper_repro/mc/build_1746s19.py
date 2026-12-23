"""Build MC matrices for the paper's [[1746,270,7]]_7 (sweep draw seed 19) the same way as
runs/certify/mc_mats_1746.npz (seed 407; recipe of scratchpad/pacc_mc.py): weighted_support(7, 4, sphere charge)
then weighted_code(GX, mu, cols_in_X, 7).  Checks: the recipe reproduces mc_mats_1746.npz for seed 407; rank;
orthogonality; and that every weight-7 class of runs/paper_repro/corr_bias/stern7_d19.json is accepted (G0 e = 0)
and fails exactly the recorded number of outputs.  Writes mc_mats_1746s19.npz next to this script."""
import json, os, numpy as np, galois
from qmsd.weighted import weighted_support, quadric, weighted_code, class_points
import os as _os; ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))  # repo root
R = ROOT + "/"; D = os.path.dirname(os.path.abspath(__file__)); p = 7; GF = galois.GF(p)
GX, X, mu = weighted_support(7, 4, quadric(7, 4, (1, 1, 1, 1)), 7)
def build(rec):
    cols = json.load(open(R + rec))["cols_in_X"]; G0, H1, coef = weighted_code(GX, mu, cols, 7)
    return np.asarray(G0, dtype=np.int64) % p, np.asarray(H1, dtype=np.int64) % p, np.asarray(coef, dtype=np.int64) % p
G0a, H1a, _ = build("runs/certify/p7_k270_seed407.json"); z = np.load(R + "runs/certify/mc_mats_1746.npz")
same407 = bool(np.array_equal(G0a, z["G0"] % p) and np.array_equal(H1a, z["H1"] % p))
G0, H1, coef = build("runs/certify/p7_k270_seed19.json")
chk = {"recipe_reproduces_seed407_npz": same407, "differs_from_seed407": bool(not (np.array_equal(G0, G0a) and np.array_equal(H1, H1a))),
       "G0": list(G0.shape), "H1": list(H1.shape),
       "rank_G0": int(np.linalg.matrix_rank(GF(G0))), "rank_G0_H1": int(np.linalg.matrix_rank(GF(np.vstack([G0, H1])))),
       "plain_G0_H1T_zero": bool(not ((G0 @ H1.T) % p).any()),
       "weighted_G0_diag(coef)_H1T_zero": bool(not ((G0 * coef) @ H1.T % p).any()),
       "plain_G0_G0T_zero": bool(not ((G0 @ G0.T) % p).any())}
st = json.load(open(R + "runs/paper_repro/corr_bias/stern7_d19.json")); ok = []
# stern7.py indexes the class block: columns C of the punctured code whose X point has a class (cube) charge
cols19 = json.load(open(R + "runs/certify/p7_k270_seed19.json"))["cols_in_X"]; cset = set(class_points(mu, p, 1))
keep = [l for l in range(GX.shape[1]) if l not in set(cols19)]; C = np.array([j for j, l in enumerate(keep) if l in cset])
for c in st["classes"]:
    e = np.zeros(G0.shape[1], dtype=np.int64); e[C[c["supp"]]] = c["coef"]
    ok.append((not ((G0 @ e) % p).any(), int(((H1 @ e) % p != 0).sum()), c["outputs"]))
chk["stern7_classes"] = len(ok); chk["stern7_all_accepted"] = all(a for a, _, _ in ok)
chk["stern7_all_fail_recorded_outputs"] = all(f == o and f > 0 for _, f, o in ok); chk["stern7_examples"] = ok[:5]
print(json.dumps(chk, indent=1)); json.dump(chk, open(D + "/mc_mats_1746s19_checks.json", "w"), indent=1)
np.savez_compressed(D + "/mc_mats_1746s19.npz", G0=G0, H1=H1, p=p)
