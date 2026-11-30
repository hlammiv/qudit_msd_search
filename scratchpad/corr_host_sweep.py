"""Sweep of corr_host.run over (D, basis, p) in chunks of 2e4 shots (one jsonl line per finished chunk: a crash loses at most
one chunk per worker; a rerun skips chunks already in the output).  Setup (DEM + joint table) once per (D, basis) per worker.
    PYTHONPATH=.:scratchpad python scratchpad/corr_host_sweep.py jobs Dlist plist shots_low shots_high out.jsonl [tick]
(shots_low for p <= 2e-3, shots_high above)"""
import json, os, sys
from joblib import Parallel, delayed
import corr_host as CH

_ctx = {}
def task(D, b, p, n, seed, tick):
    if (D, b) not in _ctx:
        _ctx.clear(); _ctx[(D, b)] = CH.setup(D, 4, b, tick)
    return CH.run(D, b, p, n, seed, tick, ctx=_ctx[(D, b)])

if __name__ == "__main__":
    jobs = int(sys.argv[1]); Ds = [int(x) for x in sys.argv[2].split(",")]; ps = [float(x) for x in sys.argv[3].split(",")]
    lo, hi, out = int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    tick = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    CHK = 20000
    done = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); done.add((r["D"], r["basis"], r["p"], r["seed"]))
    tasks = []
    for D in sorted(Ds, reverse=True):
        for b in "ZX":
            for p in ps:
                n = lo if p <= 2e-3 else hi
                for k in range(0, n, CHK):
                    seed = 1000 + k // CHK
                    if (D, b, p, seed) not in done:
                        tasks.append((D, b, p, min(CHK, n - k), seed, tick))
    print("tasks", len(tasks), "skipped", len(done), flush=True)
    gen = Parallel(n_jobs=jobs, return_as="generator_unordered", batch_size=1)(delayed(task)(*t) for t in tasks)
    for r in gen:
        open(out, "a").write(json.dumps(r) + "\n")
        print(r["D"], r["basis"], r["p"], r["shots"], "base", r["fails_base"], "corr", r["fails_corr"], r["seconds"], "s", flush=True)
    print("done", flush=True)
