"""Sweep of corr_csum.run: one task per (D, basis, csum) (setup once), looping over p and 1e4-shot chunks; each finished chunk
is appended to the output by the worker (partial saves; a rerun skips chunks already there).
    PYTHONPATH=.:scratchpad python scratchpad/corr_csum_sweep.py jobs Dlist plist shots_low shots_high out.jsonl [tick]"""
import json, os, sys, time
from joblib import Parallel, delayed
import corr_csum as CC
from primepower_msd.logical_csum import CsumExperiment

CHK = 10000
def group(D, b, cs, plist, lo, hi, out, tick, done):
    ex = None; n_new = 0
    for p in plist:
        n = lo if p <= 2e-3 else hi
        for k in range(0, n, CHK):
            seed = 2000 + k // CHK
            if (D, b, cs, p, seed) in done:
                continue
            if ex is None:
                ex = CsumExperiment(D, 4, b, csum=cs, decoder="seq", tick_idle=tick)
            r = CC.run(D, b, p, min(CHK, n - k), seed, cs, tick, ex=ex)
            with open(out, "a") as f:
                f.write(json.dumps(r) + "\n")
            print(D, b, cs, p, r["shots"], "base", r["fails_base"], "corr", r["fails_corr"], r["seconds"], "s", flush=True)
            n_new += 1
    return n_new

if __name__ == "__main__":
    jobs = int(sys.argv[1]); Ds = [int(x) for x in sys.argv[2].split(",")]; ps = [float(x) for x in sys.argv[3].split(",")]
    lo, hi, out = int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    tick = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    done = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); done.add((r["D"], r["basis"], r["csum"], r["p"], r["seed"]))
    groups = [(D, b, cs) for D in sorted(Ds, reverse=True) for b in "ZX" for cs in (True, False)]
    print("groups", len(groups), "chunks done", len(done), flush=True)
    res = Parallel(n_jobs=jobs, batch_size=1)(delayed(group)(D, b, cs, ps, lo, hi, out, tick, done) for D, b, cs in groups)
    print("done", sum(res), "chunks", flush=True)
