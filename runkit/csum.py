"""Correlated logical CSUM at D = 15 (MEAS_DISTILL future-work item 2): one more distance for the CSUM / memory fit.

Chunks of 10 000 shots of corr_csum.run (base = the record 'seq' decoder, corr = the correlated X<->Z decoder, same shots),
seeds 2000 + k, one json line per chunk in exactly the format of corr_csum_chunks.py, so the lines merge with the D <= 13
data.  The expensive, p-independent part of the setup (corr_csum.csum_model: DEMs, shadows, joint tables) is pickled once per
(D, basis, csum) under runkit/cache/; each worker then builds the decoders for its p in a minute or two.

    python runkit/csum.py selftest                            # D = 5, ~2 CPU-min: counts must match the stored ones
    python runkit/csum.py prepare --workers 4                 # the 4 model pickles at D = 15 (run once per machine)
    python runkit/csum.py run --workers 8 [--shard 0/3] [--max-chunks 8] [--matcher fb]
    python runkit/csum.py status
    python runkit/csum.py merge FILE.jsonl [FILE.jsonl ...]   # dedupe + per-(basis, csum, p) totals
"""
import argparse
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402

TICK, d, CHK = 1.0, 4, 10_000
# chunks per (p): D = 13 gave 3-10 correlated failures per 1e4 at 3e-3 and 32-73 at 4e-3 (per basis); D = 15 should be ~2x
# lower, so 10 chunks at 3e-3 and 3 at 4e-3 give ~20-50 failures per basis.  csum=False (two-patch memory over the same
# rounds) is the reference the CSUM/memory ratio needs; it is the second tier (run after the csum=True chunks).
PLAN = {15: [(3e-3, 10), (4e-3, 3)]}
# measured here (2026-12-10): D = 15 model build 53 CPU-min and 1.45 GB per basis (40 MB pickle)
CACHE = os.path.join(C.KIT, "cache")
# selftest: D = 5, csum, 2 000 shots, seed 2000 -> (fails_base, fails_corr), from the reference code (2026-12-10)
SELFTEST = [(5, "X", 3e-3, (146, 74)), (5, "X", 2e-3, (51, 14))]


def model_path(D, basis, cs):
    return os.path.join(CACHE, f"csum_model_D{D}_{basis}_{int(cs)}_tick{TICK:g}.pkl")


def build_model(D, basis, cs):
    fn = model_path(D, basis, cs)
    if os.path.exists(fn):
        return D, basis, cs, "cached", 0, 0
    import corr_csum as CC
    from primepower_msd.logical_csum import CsumExperiment
    c0 = time.process_time()
    ex = CsumExperiment(D, d, basis, csum=cs, decoder="seq", tick_idle=TICK)
    m = CC.csum_model(ex)
    os.makedirs(CACHE, exist_ok=True)
    with open(fn + ".tmp", "wb") as f:
        pickle.dump(dict(ex=ex, model=m, rev=C.git_rev()), f)
    os.replace(fn + ".tmp", fn)
    return D, basis, cs, "built", round(time.process_time() - c0), round(C.peak_rss_gb(), 2)


_W = {}


def worker_decoders(D, basis, cs, p, matcher):
    key = (D, basis, cs, p, matcher)
    if key not in _W:
        import corr_csum as CC
        _W.clear()                                     # one setup per worker at a time (memory)
        if not os.path.exists(model_path(D, basis, cs)):
            build_model(D, basis, cs)
        blob = pickle.load(open(model_path(D, basis, cs), "rb"))
        ex = blob["ex"]
        cs_ = CC.CorrSeq(ex, p, matcher=matcher, model=blob["model"])
        _W[key] = (ex, cs_)
    return _W[key]


def run_chunks(D, basis, cs, p, seeds, out, matcher, pause_gb):
    import corr_csum as CC
    recs = []
    for seed in seeds:
        if (D, basis, cs, p, seed) in done_set([out]):
            continue
        C.wait_for_memory(pause_gb)
        c0 = time.process_time()
        ex, cdec = worker_decoders(D, basis, cs, p, matcher)
        r = CC.run(D, basis, p, CHK, seed, cs, TICK, d=d, ex=ex, decs=(cdec.base, cdec))
        r.update(matcher=matcher, cpu_s=round(time.process_time() - c0), peak_gb=round(C.peak_rss_gb(), 2), **C.host_info())
        C.append_jsonl(out, r)
        recs.append(r)
    return recs


def done_set(files):
    s = set()
    for fn in files:
        for r in C.read_jsonl(fn):
            s.add((r["D"], r["basis"], r["csum"], r["p"], r["seed"]))
    return s


def all_chunks(Ds, with_memory):
    """Deterministic chunk list, csum=True first, then (optionally) the memory reference."""
    T = []
    for cs in ((True, False) if with_memory else (True,)):
        for D in Ds:
            for p, n in PLAN[D]:
                for b in "ZX":
                    T += [(D, b, cs, p, 2000 + k) for k in range(n)]
    return T


def cmd_prepare(args):
    keys = [(D, b, cs) for D in args.D for b in "ZX" for cs in ((True, False) if args.with_memory else (True,))]
    print(f"building {len(keys)} model pickles (D = 15: tens of CPU-minutes each, ~1 GB)", flush=True)
    C.pool_map(build_model, keys, args.workers, args.mem_gb,
               on_result=lambda t, r: print("model", r[:4], "cpu s", r[4], "peak GB", r[5], flush=True))


def cmd_run(args):
    os.makedirs(os.path.dirname(args.out_file), exist_ok=True)
    T = all_chunks(args.D, args.with_memory)
    i, m = C.parse_shard(args.shard)
    done = done_set([args.out_file] + (args.also_done or []))
    pick = set(C.parse_range(args.chunks, len(T)))
    mine = [t for j, t in enumerate(T) if j in pick and j % m == i and t not in done]
    if args.max_chunks:
        mine = mine[:args.max_chunks]
    if args.dry_run:
        print(f"{len(T)} chunks in the plan; shard {i}/{m} would run {len(mine)}:", ", ".join(str(t[:5]) for t in mine[:6]), "...")
        return
    print(f"{len(T)} chunks in the plan; shard {i}/{m}: {len(mine)} to run ({len(done)} done)", flush=True)
    groups = {}
    for D, b, cs, p, seed in mine:                    # a worker keeps its decoders across the seeds of one group
        groups.setdefault((D, b, cs, p), []).append(seed)
    missing = sorted({(D, b, cs) for D, b, cs, _ in groups if not os.path.exists(model_path(D, b, cs))})
    if missing:                                       # once, before the workers (each D = 15 model: ~50 CPU-min, 1.5 GB)
        print("building models", missing, flush=True)
        C.pool_map(build_model, missing, min(len(missing), args.workers), args.mem_gb,
                   on_result=lambda t, r: print("model", r[:4], "cpu s", r[4], "peak GB", r[5], flush=True))
    tasks = [(D, b, cs, p, [seed], args.out_file, args.matcher, args.pause_below_gb)
             for (D, b, cs, p), seeds in groups.items() for seed in seeds]
    prog = C.Progress(len(mine), "csum")

    def report(t, recs):
        for r in recs:
            prog.tick(f"D{r['D']} {r['basis']} csum={r['csum']} p={r['p']} seed={r['seed']}: base {r['fails_base']} "
                      f"corr {r['fails_corr']} ({r['cpu_s'] / 3600:.2f} cpu-h, peak {r['peak_gb']} GB)")
    C.pool_map(run_chunks, tasks, args.workers, args.mem_gb, on_result=report)


def cmd_status(args):
    T = all_chunks(args.D, args.with_memory)
    done = done_set([args.out_file])
    print(f"{args.out_file}: {sum(t in done for t in T)}/{len(T)} chunks of the plan done")


def cmd_merge(args):
    from math import sqrt
    seen, rows = set(), {}
    for fn in args.files:
        for r in C.read_jsonl(fn):
            k = (r["D"], r["basis"], r["csum"], r["p"], r["seed"])
            if k in seen:
                continue
            seen.add(k)
            a = rows.setdefault(k[:4], [0, 0, 0, 0.0])
            a[0] += r["shots"]; a[1] += r["fails_base"]; a[2] += r["fails_corr"]; a[3] += r.get("cpu_s", r.get("seconds", 0))
    print(f"{'D':>3} {'basis':5} {'csum':5} {'p':>7} {'shots':>8} {'base':>6} {'corr':>6} {'corr rate':>10} {'+-':>8} {'cpu-h':>7}")
    for k in sorted(rows):
        n, fb, fc, s = rows[k]
        print(f"{k[0]:>3} {k[1]:5} {str(k[2]):5} {k[3]:>7g} {n:>8} {fb:>6} {fc:>6} {fc / n:>10.2e} {sqrt(max(fc, 1)) / n:>8.1e} {s / 3600:>7.1f}")
    if args.json:
        seen2 = set()
        with open(args.json, "w") as f:
            for fn in args.files:
                for r in C.read_jsonl(fn):
                    k = (r["D"], r["basis"], r["csum"], r["p"], r["seed"])
                    if k not in seen2:
                        seen2.add(k); f.write(__import__("json").dumps(r) + "\n")
        print("deduplicated lines ->", args.json)


def _selftest_one(D, b, p, matcher):
    import corr_csum as CC
    from primepower_msd.logical_csum import CsumExperiment
    c0 = time.process_time()
    ex = CsumExperiment(D, d, b, csum=True, decoder="seq", tick_idle=TICK)
    m = pickle.loads(pickle.dumps(CC.csum_model(ex)))          # through a pickle, as the real runs
    cs = CC.CorrSeq(ex, p, matcher=matcher, model=m)
    r = CC.run(D, b, p, 2000, 2000, True, TICK, d=d, ex=ex, decs=(cs.base, cs))
    return (r["fails_base"], r["fails_corr"]), round(time.process_time() - c0), round(C.peak_rss_gb(), 2)


def cmd_selftest(args):
    ok = True

    def check(t, res):
        nonlocal ok
        got, cpu, peak = res
        ref = next(x[3] for x in SELFTEST if x[:3] == t[:3])
        exact = got == ref
        close = got[0] == ref[0] and abs(got[1] - ref[1]) <= 2
        good = exact or (args.matcher == "fb" and close)
        ok &= good
        print(f"selftest csum D={t[0]} {t[1]} p={t[2]}: (base, corr) = {got}, reference {ref}, {cpu} cpu-s, peak {peak} GB -> "
              + ("PASS" if good else "FAIL"), flush=True)
    C.pool_map(_selftest_one, [(D, b, p, args.matcher) for D, b, p, _ in SELFTEST], min(2, args.workers), args.mem_gb, on_result=check)
    print("csum selftest", "PASS" if ok else "FAIL")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["prepare", "run", "status", "merge", "selftest"])
    ap.add_argument("--D", type=lambda s: [int(x) for x in s.split(",")], default=[15])
    ap.add_argument("--with-memory", action="store_true", help="also the csum=False two-patch memory reference (second tier)")
    ap.add_argument("--out-file", default=os.path.join(C.KIT, "out", "csum", "csum_D15.jsonl"))
    ap.add_argument("--also-done", nargs="*", help="other jsonl files whose chunks count as done")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--mem-gb", type=float, default=10.0,
                    help="address-space cap per worker (GB); a D = 15 chunk passes 4 GB (2026-12-11: every task died at the old 4 GB cap)")
    ap.add_argument("--pause-below-gb", type=float, default=0)
    ap.add_argument("--shard", help="i/m: take chunks with index %% m == i")
    ap.add_argument("--max-chunks", type=int, default=0)
    ap.add_argument("--chunks", help="plan indices to consider, e.g. 0-3 or 5,9 (see ticket.py)")
    ap.add_argument("--dry-run", action="store_true", help="run: list what this shard would do, run nothing")
    ap.add_argument("--matcher", choices=["pymatching", "fb"], default="pymatching")
    ap.add_argument("--json", help="merge: also write the deduplicated lines here")
    ap.add_argument("files", nargs="*")
    args = ap.parse_args()
    dict(prepare=cmd_prepare, run=cmd_run, status=cmd_status, merge=cmd_merge, selftest=cmd_selftest)[args.cmd](args)


if __name__ == "__main__":
    main()
