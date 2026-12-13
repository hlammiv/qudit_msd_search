"""d = 8 checks for the paper (referee card RF-C1): does the correlated decoding behave at d = 8 as at d = 4?

Two jobs, each cut into small chunks that merge by copying files together:

  escape  The correlated escape at d = 8, p = 1e-3: scratchpad/corr_escape.py (clean frames, no priors), 1e6 shots in
          chunks of 5 000 with the seeds of the d = 4 reference run (corr_escape.py 1e-3 1000000 6 3 4, i.e. seed 3 ->
          chunk seeds 300000 + k).  Every kept shot's readout values are saved, so `merge` reports the failure values
          b' - a' (mod 8) at every syndrome-gap cut, next to the d = 4 run (runs/surface/corr_escape_d4_p1e-3_s3.json).
  host    corr_host at d = 8, D = 9, 11, p = 2e-3, 3e-3, both bases, base and correlated decoders on the same shots.
  csum    corr_csum at d = 8, D = 9, 11 (CSUM and two-patch memory), same grid.  host/csum shot counts are those of the
          d = 4 sweep (runs/surface/lenore_corr_*_20261130), lines in the format of runs/surface/corr_d8_check.jsonl
          (D = 5, 7), so `merge` puts D = 5..11 at d = 8 next to d = 4.

    python runkit/d8.py selftest                         # ~5 CPU-min: one d = 4 escape chunk + one d = 8 host chunk vs stored
    python runkit/d8.py plan                             # chunk list with CPU-hour estimates
    python runkit/d8.py run escape|host|csum --workers 8 [--shard 0/3] [--chunks 0-9] [--max-chunks N] [--dry-run]
    python runkit/d8.py status
    python runkit/d8.py merge [DIR ...]                  # default: runkit/out/d8
"""
import argparse
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402  (sets threads, paths, cwd)

# RUNKIT_D=4 reruns the d = 4 reference escape (same seeds) with this copy's sampler, e.g. the fixed one (2026-12-12)
d = int(os.environ.get("RUNKIT_D", "8"))
P_ESC, SHOTS_ESC, CH_ESC, SEED_ESC = 1e-3, 1_000_000, 5000, 3
OUT = os.path.join(C.KIT, "out", "d8" if d == 8 else f"d{d}")
# (kind, D, p) -> (total shots per basis, chunk size): the d = 4 sweep's counts
GRID = {("host", D, p): ((100_000 if p <= 2e-3 else 40_000), 20_000) for D in (9, 11) for p in (2e-3, 3e-3)}
GRID.update({("csum", D, p): ((60_000 if p <= 2e-3 else 20_000), 10_000) for D in (9, 11) for p in (2e-3, 3e-3)})
# CPU-seconds per chunk at d = 8, estimated from the d = 8 D = 7 check (2.4x d = 4 for host, 2x for csum) and the d = 4 sweep
CPU_S = {("host", 9): 1400, ("host", 11): 2600, ("csum", 9): 3200, ("csum", 11): 4600, ("escape", None): 550}
D4_ESC = "runs/surface/corr_escape_d4_p1e-3_s3"
D8_CHECK = "runs/surface/corr_d8_check.jsonl"


# ---------------------------------------------------------------------------------------------------------- chunk lists
def esc_chunks():
    """[(k, basis, n, seed)]: the chunking of corr_escape.main (seed * 100000 + k)."""
    return [(k, b, min(CH_ESC, SHOTS_ESC - i), SEED_ESC * 100_000 + k) for k, i in enumerate(range(0, SHOTS_ESC, CH_ESC)) for b in "ZX"]


def dec_chunks(kind):
    """[(kind, D, basis, csum, p, seed, n)], cheap first (D = 9 before 11, then 3e-3 before 2e-3), CSUM before memory."""
    T = []
    for cs in ((None,) if kind == "host" else (True, False)):
        for D in (9, 11):
            for p in (3e-3, 2e-3):
                tot, n = GRID[(kind, D, p)]
                base = 1000 if kind == "host" else 2000
                T += [(kind, D, b, cs, p, base + k, n) for k in range(tot // n) for b in "ZX"]
    return T


def chunks(job):
    return esc_chunks() if job == "escape" else dec_chunks(job)


def cpu_h(job, t):
    return (CPU_S[("escape", None)] if job == "escape" else CPU_S[(job, t[1])] * t[6] / (20_000 if job == "host" else 10_000)) / 3600


# ---------------------------------------------------------------------------------------------------------- escape
def esc_file(out, k, b):
    return os.path.join(out, "escape", f"c{k:03d}_{b}.npz")


def run_esc(k, b, n, seed, out, dd=d):
    import numpy as np
    import corr_escape as CE
    c0 = time.process_time()
    CE.cached_setup(dd, b, P_ESC)
    _, rows, nch = CE.run_chunk(dd, b, P_ESC, n, seed)
    R = np.array([(k * CH_ESC + r[0],) + r[1:] for r in rows], float).reshape(-1, 8)
    meta = dict(k=k, basis=b, n=n, seed=seed, d=dd, p=P_ESC, cpu_s=round(time.process_time() - c0), peak_gb=round(C.peak_rss_gb(), 2),
                changed_per_shot=nch, **C.host_info())
    if out:
        C.save_npz_atomic(esc_file(out, k, b), rows=R, meta=json.dumps(meta),
                          cols="shot, flip_base, gapsyn_base, flip_corr, gapsyn_corr, cert, gap_base, gap_corr")
    return meta if out else (meta, R)


def esc_done(dirs):
    import glob
    out = {}
    for dr in dirs:
        for fn in glob.glob(os.path.join(dr, "escape", "c*_*.npz")):
            k, b = os.path.basename(fn)[1:-4].split("_")
            out.setdefault((int(k), b), fn)
    return out


# ---------------------------------------------------------------------------------------------------------- host / csum
_W = {}


def run_dec(kind, D, b, cs, p, seed, n, out_file):
    """One chunk, as corr_d8_check.batch (decoders kept per worker across chunks of the same (kind, D, basis, csum, p))."""
    import corr_host as CH
    import corr_csum as CC
    c0 = time.process_time()
    key = (kind, D, b, cs, p)
    if key not in _W:
        _W.clear()                                  # one setup per worker at a time (memory)
        if kind == "host":
            _W[key] = CH.setup(D, d, b, 1.0)
        else:
            from primepower_msd.logical_csum import CsumExperiment
            ex = CsumExperiment(D, d, b, csum=cs, decoder="seq", tick_idle=1.0)
            _W[key] = (ex, (ex.make_decoder(p), CC.CorrSeq(ex, p)))
    if kind == "host":
        r = CH.run(D, b, p, n, seed, 1.0, d=d, ctx=_W[key])
    else:
        ex, decs = _W[key]
        r = CC.run(D, b, p, n, seed, cs, 1.0, d=d, ex=ex, decs=decs)
    r.update(kind=kind, csum=cs, d=d, cpu_s=round(time.process_time() - c0), peak_gb=round(C.peak_rss_gb(), 2), **C.host_info())
    if out_file:
        C.append_jsonl(out_file, r)
    return r


def dec_key(r):
    return (r["kind"], r["D"], r["basis"], r.get("csum"), r["p"], r["seed"])


def dec_done(files):
    s = {}
    for fn in files:
        for r in C.read_jsonl(fn):
            s.setdefault(dec_key(r), r)
    return s


def dec_file(out, kind):
    return os.path.join(out, f"{kind}_d8.jsonl")


# ---------------------------------------------------------------------------------------------------------- commands
def cmd_plan(args):
    for job in ("escape", "host", "csum"):
        T = chunks(job)
        print(f"{job:7s} {len(T):4d} chunks, ~{sum(cpu_h(job, t) for t in T):6.0f} CPU-h (estimate), ~1-3 GB per worker")


def todo_of(args, job):
    T = chunks(job)
    i, m = C.parse_shard(args.shard)
    pick = set(C.parse_range(args.chunks, len(T)))
    if job == "escape":
        done = esc_done([args.out])
        mine = [t for j, t in enumerate(T) if j in pick and j % m == i and (t[0], t[1]) not in done]
    else:
        done = dec_done([dec_file(args.out, job)])
        mine = [t for j, t in enumerate(T) if j in pick and j % m == i and t[:6] not in done]
    return T, (mine[:args.max_chunks] if args.max_chunks else mine)


def cmd_run(args):
    job = args.job
    T, mine = todo_of(args, job)
    print(f"{job}: {len(T)} chunks in the plan; this shard: {len(mine)} to run (~{sum(cpu_h(job, t) for t in mine):.0f} CPU-h)", flush=True)
    if args.dry_run or not mine:
        print("first:", ", ".join(str(t[:6]) for t in mine[:6]))
        return
    os.makedirs(os.path.join(args.out, "escape"), exist_ok=True)
    C.wait_for_memory(args.pause_below_gb)
    prog = C.Progress(len(mine), f"d8 {job}")
    if job == "escape":
        import corr_escape as CE                    # the setup pickles once, before the workers (memory)
        for b in "ZX":
            t1 = time.time(); CE.cached_setup(d, b, P_ESC); print("setup", b, round(time.time() - t1), "s", flush=True)
        tasks = [(k, b, n, seed, args.out) for k, b, n, seed in mine]
        C.pool_map(run_esc, tasks, args.workers, args.mem_gb,
                   on_result=lambda t, r: prog.tick(f"c{r['k']:03d}_{r['basis']} {r['cpu_s'] / 3600:.2f} cpu-h, peak {r['peak_gb']} GB"))
    else:
        mine.sort(key=lambda t: (t[1], t[2], str(t[3]), t[4], t[5]))     # chunks of one setup next to each other
        tasks = [t + (dec_file(args.out, job),) for t in mine]
        C.pool_map(run_dec, tasks, args.workers, args.mem_gb,
                   on_result=lambda t, r: prog.tick(f"{job} D{r['D']} {r['basis']} csum={r['csum']} p={r['p']} seed={r['seed']}: "
                                                    f"base {r['fails_base']} corr {r['fails_corr']} ({r['cpu_s'] / 3600:.2f} cpu-h)"))


def cmd_status(args):
    for job in ("escape", "host", "csum"):
        T = chunks(job)
        if job == "escape":
            done = esc_done([args.out]); n = sum((t[0], t[1]) in done for t in T)
        else:
            done = dec_done([dec_file(args.out, job)]); n = sum(t[:6] in done for t in T)
        print(f"{job:7s} {n}/{len(T)} chunks done in {args.out}")


def esc_summary(Z, X, dd, cuts=range(0, 14)):
    """As corr_escape.summary, plus the histogram of the failure values (b' - a') mod d at each cut."""
    import numpy as np
    iz = {int(r[0]): r for r in Z}; ix = {int(r[0]): r for r in X}
    com = sorted(set(iz) & set(ix))
    A = np.array([iz[s] for s in com]); B = np.array([ix[s] for s in com])
    out = {"kept_both": len(com)}
    for name, f, g in (("base", 1, 2), ("corr", 3, 4)):
        v = ((B[:, f] - A[:, f]) % dd).astype(int)
        gm = np.minimum(A[:, g], B[:, g])
        out[name] = {c: [int((gm >= c).sum()), int(((v != 0) & (gm >= c)).sum()),
                         np.bincount(v[(v != 0) & (gm >= c)], minlength=dd).tolist()] for c in cuts}
    return out


def cmd_merge(args):
    import numpy as np
    dirs = args.dirs or [args.out]
    files = esc_done(dirs)
    T = esc_chunks()
    have = [t for t in T if (t[0], t[1]) in files]
    ks = sorted({t[0] for t in have if (t[0], "Z") in files and (t[0], "X") in files})
    if ks:
        Z = np.concatenate([np.load(files[(k, "Z")])["rows"] for k in ks])
        X = np.concatenate([np.load(files[(k, "X")])["rows"] for k in ks])
        sm = esc_summary(Z, X, d)
        ref = json.load(open(D4_ESC + ".json")) if os.path.exists(D4_ESC + ".json") else None
        print(f"escape d = {d}, p = 1e-3: {len(ks)} of {SHOTS_ESC // CH_ESC} chunks ({len(ks) * CH_ESC} shots), kept by both {sm['kept_both']}"
              + (f"; d = 4 reference: {ref['shots']} shots, kept {ref['kept_both']}" if ref else ""))
        print(f"{'cut':>3} | {f'd={d} kept':>9} {'base':>5} {'corr':>5} {'corr rate':>9} | {'d=4 kept':>9} {'corr':>5} {'corr rate':>9} | d={d} corr failure values")
        for c in range(0, 14):
            k8, f8, h8 = sm["corr"][c]; b8 = sm["base"][c][1]
            r4 = ref["corr"][str(c)] if ref else [0, 0]
            print(f"{c:>3} | {k8:>9} {b8:>5} {f8:>5} {f8 / max(k8, 1):>9.2e} | {r4[0]:>9} {r4[1]:>5} {r4[1] / max(r4[0], 1):>9.2e} | {h8[1:]}")
        sm.update(d=d, p=P_ESC, chunks=len(ks), shots=len(ks) * CH_ESC)
        C.save_json_atomic(os.path.join(args.out, f"escape_d{d}_summary.json"), sm)
    else:
        print("escape: no chunk present in both bases yet")
    # host / csum: d = 8 (this kit + the D = 5, 7 check) next to d = 4
    import glob
    from math import sqrt
    rows8 = dec_done(sorted({f for dr in dirs for f in glob.glob(os.path.join(dr, "*_d8.jsonl"))}) + [D8_CHECK])
    rows4 = {}
    for fn in glob.glob("runs/surface/lenore_corr_*_20261130/corr_*_tick1.jsonl"):
        kind = "host" if "host" in os.path.basename(fn) else "csum"
        for r in C.read_jsonl(fn):
            if "fails_corr" in r:
                rows4.setdefault((kind, r["D"], r["basis"], r.get("csum"), r["p"], r["seed"]), r)

    def agg(rows):
        a = {}
        for k, r in rows.items():
            x = a.setdefault(k[:5], [0, 0, 0])
            x[0] += r["shots"]; x[1] += r["fails_base"]; x[2] += r["fails_corr"]
        return a
    a8, a4 = agg(rows8), agg(rows4)
    print(f"\n{'kind':5} {'D':>2} {'b':1} {'csum':5} {'p':>6} | {'d=8 shots':>9} {'base':>5} {'corr':>5} {'corr rate':>9} | "
          f"{'d=4 shots':>9} {'corr':>5} {'corr rate':>9} | {'ratio 8/4':>9}")
    for k in sorted(a8, key=str):
        n8, b8, f8 = a8[k]; n4, _, f4 = a4.get(k, [0, 0, 0])
        r8, r4 = f8 / n8, (f4 / n4 if n4 else float("nan"))
        rat = r8 / r4 if n4 and f4 else float("nan")
        err = rat * sqrt(1 / max(f8, 1) + 1 / max(f4, 1)) if n4 and f4 else float("nan")
        print(f"{k[0]:5} {k[1]:>2} {k[2]:1} {str(k[3]):5} {k[4]:>6g} | {n8:>9} {b8:>5} {f8:>5} {r8:>9.2e} | {n4:>9} {f4:>5} {r4:>9.2e} | "
              f"{rat:>5.2f}+-{err:.2f}")


# ---------------------------------------------------------------------------------------------------------- selftest
def _st_esc():
    import numpy as np
    meta, R = run_esc(0, "Z", CH_ESC, SEED_ESC * 100_000, None, dd=4)
    z = np.load(D4_ESC + ".npz", allow_pickle=True)
    ref = np.array(z["Z"], float)
    ref = ref[ref[:, 0] < CH_ESC]
    ok = R.shape == ref.shape and np.array_equal(R[:, [0, 1, 3, 5]], ref[:, [0, 1, 3, 5]]) and np.allclose(R, ref, atol=1e-4)
    return "escape d=4 chunk 0 Z", ok, f"{len(R)} kept rows vs {len(ref)} stored", meta["cpu_s"]


def _st_host():
    r = run_dec("host", 5, "Z", None, 3e-3, 1000, 20_000, None)
    ref = next(x for x in C.read_jsonl(D8_CHECK) if (x["kind"], x["D"], x["basis"], x["p"], x["seed"]) == ("host", 5, "Z", 3e-3, 1000))
    got, want = (r["fails_base"], r["fails_corr"]), (ref["fails_base"], ref["fails_corr"])
    return "host d=8 D=5 Z 3e-3 seed 1000", got == want, f"(base, corr) {got} vs stored {want}", r["cpu_s"]


def _st(which):
    return {"esc": _st_esc, "host": _st_host}[which]()


def cmd_selftest(args):
    ok_all = True

    def show(t, r):
        nonlocal ok_all
        name, ok, msg, cpu = r
        ok_all &= ok
        print(f"selftest {name}: {msg}, {cpu} cpu-s -> {'PASS' if ok else 'FAIL'}", flush=True)
    C.pool_map(_st, [("esc",), ("host",)], min(2, args.workers), args.mem_gb, on_result=show)
    print("d8 selftest", "PASS" if ok_all else "FAIL")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["plan", "run", "status", "merge", "selftest"])
    ap.add_argument("job", nargs="?", help="run: escape, host or csum")
    ap.add_argument("dirs", nargs="*", help="merge: output roots to combine (default runkit/out/d8)")
    ap.add_argument("--out", default=OUT)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--mem-gb", type=float, default=6.0, help="address-space cap per worker (GB)")
    ap.add_argument("--pause-below-gb", type=float, default=0)
    ap.add_argument("--shard", help="i/m: take chunks with index %% m == i")
    ap.add_argument("--chunks", help="plan indices, e.g. 0-9 or 5,9")
    ap.add_argument("--max-chunks", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.cmd == "merge" and args.job:            # `merge DIR ...`: the first DIR lands in job
        args.dirs = [args.job] + args.dirs
    if args.cmd == "run" and args.job not in ("escape", "host", "csum"):
        ap.error("run needs a job: escape, host or csum")
    dict(plan=cmd_plan, run=cmd_run, status=cmd_status, merge=cmd_merge, selftest=cmd_selftest)[args.cmd](args)


if __name__ == "__main__":
    main()
