"""Round-one sampling of [[99,22,3]]_11 at eps under uniform Z noise.  Stores, for every accepted block, the
residual output errors r_i = h_i . e mod p (what the magic states carry into round two), plus the number of
accepted blocks after each batch of shots (so a prefix of the run can be used).  Checkpointed per batch.
usage: PYTHONPATH=. python corr_mc.py EPS SHOTS SEED OUT.npz"""
import sys, os, time, numpy as np
from common import mats
eps, shots, seed, out = float(sys.argv[1]), int(float(sys.argv[2])), int(sys.argv[3]), sys.argv[4]
p = 11; G0, H1 = mats("99"); n = G0.shape[1]
G0f = (G0 % p).T.astype(np.float32); H1f = (H1 % p).T.astype(np.float32)
B = 250_000; nb = shots // B
ck = out + ".ckpt.npz"; R, cum, start = [], [], 0
if os.path.exists(ck):
    z = np.load(ck, allow_pickle=True); R = [z["R"]]; cum = list(z["cum"]); start = len(cum)
    print("resume at batch", start, flush=True)
t0 = time.time()
for b in range(start, nb):
    rng = np.random.default_rng([seed, b])                 # one stream per batch: resumable, reproducible
    hit = rng.random((B, n), dtype=np.float32) < eps
    v = rng.integers(1, p, size=(B, n), dtype=np.int8)
    e = np.where(hit, v, 0).astype(np.float32)
    ok = ~np.any(np.mod(e @ G0f, p).astype(np.int64), axis=1)
    r = np.mod(e[ok] @ H1f, p).astype(np.int8)
    R.append(r); cum.append((cum[-1] if cum else 0) + len(r))
    if (b + 1) % 20 == 0 or b == nb - 1:
        np.savez(ck + ".tmp.npz", R=np.concatenate(R), cum=np.array(cum)); os.replace(ck + ".tmp.npz", ck)
        R = [np.concatenate(R)]
        print(f"batch {b+1}/{nb} accepted {cum[-1]} ({time.time()-t0:.0f}s)", flush=True)
R = np.concatenate(R)
np.savez_compressed(out, R=R, cum=np.array(cum), batch=B, eps=eps, shots=nb * B, seed=seed)
nf = (R != 0).sum(axis=1)
print("accepted", len(R), "failing blocks", int((nf > 0).sum()), "mean wrong", nf[nf > 0].mean(), "exactly5", int((nf == 5).sum()))
