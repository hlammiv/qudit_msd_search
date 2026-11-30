"""Chunk-level version of corr_csum_sweep.py (2026-11-30): one task per batch of <= B missing 1e4-shot chunks of one (D, basis, csum, p) (decoders built once per batch; B = 3 at D >= 11, 2
at D = 9, all chunks of the p below),
largest D / p first; each worker caches its CsumExperiment and rereads the output before a chunk (skips chunks already there).
Same seeds (2000 + k) and record format as corr_csum_sweep.py, so the two outputs merge.
    PYTHONPATH=.:scratchpad python scratchpad/corr_csum_chunks.py jobs Dlist plist shots_low shots_high out.jsonl [tick]"""
import json, os, sys
from joblib import Parallel, delayed
import corr_csum as CC
from primepower_msd.logical_csum import CsumExperiment

CHK = 10000
_EX = {}

def done_set(out):
    s = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); s.add((r["D"], r["basis"], r["csum"], r["p"], r["seed"]))
    return s

def chunk(D, b, cs, p, seeds, n, out, tick):
    key = (D, b, cs); k = 0; decs = None
    for seed in seeds:
        if (D, b, cs, p, seed) in done_set(out):
            continue
        if key not in _EX:
            _EX.clear(); _EX[key] = CsumExperiment(D, 4, b, csum=cs, decoder="seq", tick_idle=tick)
        ex = _EX[key]
        if decs is None:
            decs = (ex.make_decoder(p), CC.CorrSeq(ex, p))
        r = CC.run(D, b, p, n, seed, cs, tick, ex=ex, decs=decs)
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
        print(D, b, cs, p, seed, r["shots"], "base", r["fails_base"], "corr", r["fails_corr"], r["seconds"], "s", flush=True)
        k += 1
    return k

if __name__ == "__main__":
    jobs = int(sys.argv[1]); Ds = [int(x) for x in sys.argv[2].split(",")]; ps = [float(x) for x in sys.argv[3].split(",")]
    lo, hi, out = int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    tick = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    done = done_set(out)
    tasks = []
    for D in sorted(Ds, reverse=True):
        for p in sorted(ps, reverse=True):
            n = lo if p <= 2e-3 else hi
            B = 3 if D >= 11 else 2 if D == 9 else 99
            for b in "ZX":
                for cs in (True, False):
                    miss = [2000 + k // CHK for k in range(0, n, CHK) if (D, b, cs, p, 2000 + k // CHK) not in done]
                    tasks += [(D, b, cs, p, miss[i:i + B], CHK) for i in range(0, len(miss), B)]
    print("tasks", len(tasks), "chunks to run", sum(len(t[4]) for t in tasks), "done", len(done), flush=True)
    res = Parallel(n_jobs=jobs, batch_size=1)(delayed(chunk)(*t, out, tick) for t in tasks)
    print("done", sum(res), "chunks", flush=True)
