"""Sparse one-sided Monte Carlo for a large code at small acceptance (uniform Z noise, rate eps).
Each shot draws its error count from Binomial(n, eps), positions without replacement and uniform nonzero
values, so the cost per shot is ~eps*n columns.  Records accepted blocks, failed blocks and per-output
failures.  With N accepted blocks and no failure, eps_out < 3/N at 95% confidence (rule of three).
Checkpointed: OUT.ckpt.json holds the running totals and the RNG state, and a rerun resumes.
Matrices: runs/certify/mc_mats_{LABEL}.npz, written from qmsd.weighted.weighted_code for the draws
runs/weighted/p7_m4_sphere_1756_260_cols.json (1756) and runs/certify/p7_k270_seed407.json (1746).
usage: mc_sparse_oneside.py LABEL EPS SHOTS OUT.json [SEED]   LABEL in {1756, 1746} or an m=2 code built by
mc_m2_mats.py (424_23, 666_29, 766_31; the npz then carries p)."""
import sys, os, json, time, numpy as np
lab, eps, shots, out = sys.argv[1], float(sys.argv[2]), int(float(sys.argv[3])), sys.argv[4]
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
z = np.load(f"runs/certify/mc_mats_{lab}.npz"); G0, H1 = z["G0"], z["H1"]
p = int(z["p"]) if "p" in z.files else 7    # built by weighted_code (see docstring)
G0 = np.asarray(G0, dtype=np.int64) % p; H1 = np.asarray(H1, dtype=np.int64) % p
r, n = G0.shape; k = H1.shape[0]
ck = out + ".ckpt.json"
st = {"done": 0, "acc": 0, "acc_nonzero": 0, "blk": 0, "hits": 0, "seed": seed, "rng": None}
rng = np.random.default_rng(seed)
if os.path.exists(ck):
    st = json.load(open(ck)); rng.bit_generator.state = st["rng"]; print(f"resuming at {st['done']:.3g} shots", flush=True)
B = int(os.environ.get("MC_BATCH", 100_000)); t0 = time.time()
while st["done"] < shots:
    b = min(B, shots - st["done"])
    cnt = rng.binomial(n, eps, size=b)
    nz = np.nonzero(cnt)[0]
    st["acc"] += int(b - len(nz))                       # error-free shots are accepted and correct
    # shots with errors: syndrome by sparse column sums
    for c in np.unique(cnt[nz]):
        idx = nz[cnt[nz] == c]; m_ = len(idx)
        pos = np.argsort(rng.random((m_, n)), axis=1)[:, :c] if c > n // 4 else np.array([rng.choice(n, c, replace=False) for _ in range(m_)])
        val = rng.integers(1, p, size=(m_, c))
        syn = np.einsum("rmc,mc->mr", G0[:, pos], val) % p
        ok = ~syn.any(axis=1)
        if ok.any():
            lo = np.einsum("kmc,mc->mk", H1[:, pos[ok]], val[ok]) % p != 0
            st["acc"] += int(ok.sum()); st["acc_nonzero"] += int(ok.sum())
            st["hits"] += int(lo.sum()); st["blk"] += int(lo.any(axis=1).sum())
    st["done"] += b
    st["rng"] = rng.bit_generator.state
    tmp = ck + ".tmp"; json.dump(st, open(tmp, "w")); os.replace(tmp, ck)
    if (st["done"] // B) % 50 == 0:
        print(f"{st['done']:.3g} shots: accepted {st['acc']} (nonzero {st['acc_nonzero']}), failed blocks {st['blk']} [{time.time()-t0:.0f}s]", flush=True)
N = st["acc"]
res = {"code": lab, "n": n, "k": k, "eps": eps, "shots": st["done"], "accepted": N, "accepted_nonzero_error": st["acc_nonzero"],
       "failed_blocks": st["blk"], "failed_outputs": st["hits"], "eps_out_95_upper_zero_fail": (3 / N if st["blk"] == 0 and N else None),
       "purifies_at_95": bool(st["blk"] == 0 and N and 3 / N < eps), "seed": seed}
json.dump(res, open(out, "w"), indent=1); print("RESULT", res, flush=True)
