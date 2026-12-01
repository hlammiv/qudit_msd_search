"""d = 8 spot check of the correlated X<->Z decoder (2026-12-01): host single patch (corr_host) and logical CSUM / two-patch memory
(corr_csum) at D = 5, 7, p = 2e-3, 3e-3, both bases, same shot counts as the d = 4 sweeps (lenore_corr_host_20261130,
lenore_corr_csum_20261130) to compare base -> corr ratios.  One task per (kind, D, basis, csum, p) seed batch (decoders built
once per batch); each finished chunk appended to out (rerun skips chunks there).
    PYTHONPATH=.:scratchpad python scratchpad/corr_d8_check.py jobs d out.jsonl"""
import json, os, sys
from joblib import Parallel, delayed
import corr_host as CH, corr_csum as CC
from primepower_msd.logical_csum import CsumExperiment

def done_set(out):
    s = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); s.add((r["kind"], r["D"], r["basis"], r.get("csum"), r["p"], r["seed"]))
    return s

def batch(kind, D, b, cs, p, seeds, n, d, out):
    k = 0; ctx = ex = decs = None
    for seed in seeds:
        if (kind, D, b, cs, p, seed) in done_set(out):
            continue
        if kind == "host":
            ctx = ctx or CH.setup(D, d, b, 1.0)
            r = CH.run(D, b, p, n, seed, 1.0, d=d, ctx=ctx)
        else:
            if ex is None:
                ex = CsumExperiment(D, d, b, csum=cs, decoder="seq", tick_idle=1.0); decs = (ex.make_decoder(p), CC.CorrSeq(ex, p))
            r = CC.run(D, b, p, n, seed, cs, 1.0, d=d, ex=ex, decs=decs)
        r.update(kind=kind, csum=cs, d=d)
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
        print(kind, D, b, cs, p, seed, "base", r["fails_base"], "corr", r["fails_corr"], r["seconds"], "s", flush=True)
        k += 1
    return k

if __name__ == "__main__":
    jobs, d, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    done = done_set(out); tasks = []
    for D in (7, 5):
        for p in (3e-3, 2e-3):
            for b in "ZX":
                nh = 100000 if p <= 2e-3 else 40000          # host: 2e4-shot chunks, seeds 1000 + k
                tasks.append(("host", D, b, None, p, [1000 + k for k in range(nh // 20000)], 20000))
                nc = 60000 if p <= 2e-3 else 20000           # CSUM / memory: 1e4-shot chunks, seeds 2000 + k, batches of 3
                for cs in (True, False):
                    seeds = [2000 + k for k in range(nc // 10000)]
                    tasks += [("csum", D, b, cs, p, seeds[i:i + 3], 10000) for i in range(0, len(seeds), 3)]
    print("tasks", len(tasks), "done chunks", len(done), flush=True)
    res = Parallel(n_jobs=jobs, batch_size=1)(delayed(batch)(*t, d, out) for t in tasks)
    print("done", sum(res), "chunks", flush=True)
