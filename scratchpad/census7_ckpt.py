"""Checkpointed weight-7 census on the class block of a certified sphere-charge draw (p = 7, m = 4, r = 7).
Same computation as census7_draw.py (3+4 kernel count_weight7_per_output), but draws come from
runs/certify/p7_k{K}_seed{SEED}.json (cols_in_X) and progress is saved to OUT.ckpt.npz after every block
of leading columns; rerunning the same command resumes.  Complete (all weight-7 words) together with
the mixed stage (line lemma: no RM(20,4) word of weight <= 7 off a line extends; see mixed_w7_check.py).
usage: census7_ckpt.py K SEED OUT.json"""
import sys, os, json, time, hashlib, numpy as np
from qmsd.weighted import weighted_support, quadric, class_points, weighted_code
from qmsd.structured_ad import _rank
from qmsd.mindist_nb import count_weight7_per_output
k, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; p, m, r = 7, 4, 7
rec = json.load(open(f"runs/certify/p7_k{k}_seed{seed}.json"))
GX, X, mu = weighted_support(p, m, quadric(p, m, (1, 1, 1, 1)), r)
cols = rec["cols_in_X"]; cset = set(class_points(mu, p, 1))
G0, H1, coeffs = weighted_code(GX, mu, cols, p)
keep = [l for l in range(GX.shape[1]) if l not in set(cols)]
C = [j for j, l in enumerate(keep) if l in cset]
Gc = np.ascontiguousarray(G0[:, C]); rows = [t for t in range(Gc.shape[0]) if Gc[t].any()]; Gc = np.ascontiguousarray(Gc[rows])
H1c = np.ascontiguousarray(np.asarray(H1, dtype=np.int64)[:, C] % p)
fp = hashlib.sha256(Gc.tobytes() + H1c.tobytes()).hexdigest()
print(f"k={k} seed={seed}: G0 {G0.shape} H1 {H1.shape}; class block {Gc.shape} rank {_rank(Gc.copy(), p)}", flush=True)
ck = out + ".ckpt.npz"; start, state = 0, None
if os.path.exists(ck):
    z = np.load(ck)
    if str(z["fp"]) == fp:
        start, state = int(z["next"]), (z["fails"], z["found"]); print(f"resuming at lead col {start}", flush=True)
def save(nxt, fails, found):
    tmp = out + ".tmp.npz"; np.savez(tmp, fp=fp, next=nxt, fails=fails, found=found); os.replace(tmp, ck)
t0 = time.time()
def log(lo, hi, s, found):
    print(f"  cols [{lo},{hi}) {s:.0f}s, hits so far {found} (elapsed {time.time()-t0:.0f}s)", flush=True)
L7, n_classes, per_output = count_weight7_per_output(Gc, H1c, p, block=8, log=log, start=start, state=state, save=save)
res = {"status": "done", "k": k, "seed": seed, "n": int(G0.shape[1]), "block_shape": list(Gc.shape), "weight7_block_classes": int(n_classes),
       "A7_block": int(n_classes) * (p - 1), "L7_block_per_output_mean": L7, "per_output": [int(x) for x in per_output]}
json.dump(res, open(out, "w"), indent=1)
print("RESULT:", {kk: v for kk, v in res.items() if kk != "per_output"}, flush=True)
