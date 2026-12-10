"""Look-ahead of the correlated decoder at larger D (MEAS_DISTILL future-work item 4, the part runnable now).

corr_window.py decodes the other sector in sliding windows of +-b rounds instead of over the whole record, and counts failures
of the correlated decoder with that windowed reweighting (fails_win_b{b}) next to the full-record one (fails_corr) on the same
shots.  It ran at host D <= 9 and CSUM D <= 7 (b <= 4 reproduced the full record within ~3%).  Here the same code runs at
larger D and larger b, to see whether the look-ahead the gain needs grows with D.  The main sector is still decoded over the
full record: this measures the look-ahead, it is not a real-time decoder.

Chunks: host 20 000 shots (seeds 1000 + k), CSUM 10 000 shots (seeds 2000 + k); one json line per chunk, format of
corr_window.py plus the b list.  The p-independent setups are pickled once per (kind, D, basis) under runkit/cache/.

    python runkit/window.py selftest                       # D = 3, ~1 CPU-min
    python runkit/window.py run --workers 8 [--host-D 11,13] [--csum-D 9] [--b 0,2,4,6,8] [--shard 0/2] [--max-chunks 4]
    python runkit/window.py status | merge FILE.jsonl [...]
"""
import argparse
import os
import pickle
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402

d, TICK = 4, 1.0
CACHE = os.path.join(C.KIT, "cache")
SHOTS = dict(host={2e-3: 100_000, 3e-3: 40_000}, csum={2e-3: 60_000, 3e-3: 20_000})
CHUNK = dict(host=20_000, csum=10_000)
SEED0 = dict(host=1000, csum=2000)
SELFTEST = [("host", 3, "Z", 3e-3, 1000, 4000), ("csum", 3, "X", 3e-3, 2000, 2000)]
SELFTEST_REF = {}          # filled in from runkit/data/window_selftest_ref.json when present


def setup_path(kind, D, basis):
    return os.path.join(CACHE, f"window_{kind}_D{D}_{basis}_tick{TICK:g}.pkl")


def get_setup(kind, D, basis):
    fn = setup_path(kind, D, basis)
    if os.path.exists(fn):
        return pickle.load(open(fn, "rb"))
    if kind == "host":
        import corr_host as CH
        obj = CH.setup(D, d, basis, TICK)
    else:
        import corr_csum as CC
        from primepower_msd.logical_csum import CsumExperiment
        ex = CsumExperiment(D, d, basis, csum=True, decoder="seq", tick_idle=TICK)
        obj = (ex, CC.csum_model(ex))
    os.makedirs(CACHE, exist_ok=True)
    with open(fn + ".tmp", "wb") as f:
        pickle.dump(obj, f)
    os.replace(fn + ".tmp", fn)
    return obj


_W = {}


def run_chunk(kind, D, basis, p, seed, n, bs, out, pause_gb):
    import corr_window as CW
    C.wait_for_memory(pause_gb)
    CW.BS = tuple(bs)                                  # corr_window reads its b list at call time
    c0 = time.process_time()
    key = (kind, D, basis, p)
    if key not in _W:
        _W.clear()
        obj = get_setup(kind, D, basis)
        if kind == "csum":
            import corr_csum as CC
            ex, m = obj
            cs = CC.CorrSeq(ex, p, model=m)
            obj = (ex, (cs.base, cs))
        _W[key] = obj
    obj = _W[key]
    if kind == "host":
        r = CW.host_chunk(obj, D, basis, p, n, seed, d)
    else:
        ex, decs = obj
        r = CW.csum_chunk(ex, decs, D, basis, p, n, seed, True, d)
    r.update(kind=kind, D=D, basis=basis, csum=True if kind == "csum" else None, p=p, shots=n, seed=seed, d=d, bs=list(bs),
             cpu_s=round(time.process_time() - c0), peak_gb=round(C.peak_rss_gb(), 2), **C.host_info())
    if out:
        C.append_jsonl(out, r)
    return r


def all_chunks(host_D, csum_D):
    T = []
    for kind, Ds in (("host", host_D), ("csum", csum_D)):
        for D in Ds:
            for p in (3e-3, 2e-3):
                for b in "ZX":
                    n = SHOTS[kind][p]
                    T += [(kind, D, b, p, SEED0[kind] + k, CHUNK[kind]) for k in range(n // CHUNK[kind])]
    return T


def done_set(files, bs):
    s = set()
    for fn in files:
        for r in C.read_jsonl(fn):
            if set(bs) <= set(r.get("bs", (0, 1, 2, 4))):
                s.add((r["kind"], r["D"], r["basis"], r["p"], r["seed"]))
    return s


def cmd_run(args):
    os.makedirs(os.path.dirname(args.out_file), exist_ok=True)
    T = all_chunks(args.host_D, args.csum_D)
    i, m = C.parse_shard(args.shard)
    done = done_set([args.out_file], args.b)
    pick = set(C.parse_range(args.chunks, len(T)))
    mine = [t for j, t in enumerate(T) if j in pick and j % m == i and t[:5] not in done]
    mine.sort(key=lambda t: (t[0], t[1], t[2], t[3]))  # same setup back to back
    if args.max_chunks:
        mine = mine[:args.max_chunks]
    if args.dry_run:
        print(f"{len(T)} chunks in the plan; shard {i}/{m} would run {len(mine)}:", ", ".join(str(t[:5]) for t in mine[:6]), "...")
        return
    print(f"{len(T)} chunks in the plan; shard {i}/{m}: {len(mine)} to run ({len(done)} done); b = {args.b}", flush=True)
    for kind, D, b in sorted({(t[0], t[1], t[2]) for t in mine}):     # setups once, before the workers
        if not os.path.exists(setup_path(kind, D, b)):
            print("building setup", kind, D, b, flush=True)
            C.pool_map(get_setup, [(kind, D, b)], 1, args.mem_gb)
    prog = C.Progress(len(mine), "window")
    C.pool_map(run_chunk, [t + (args.b, args.out_file, args.pause_below_gb) for t in mine], args.workers, args.mem_gb,
               on_result=lambda t, r: prog.tick(f"{r['kind']} D{r['D']} {r['basis']} p={r['p']} seed={r['seed']}: corr {r['fails_corr']} "
                                                f"win {[r[f'fails_win_b{x}'] for x in r['bs']]} ({r['cpu_s'] / 3600:.2f} cpu-h, {r['peak_gb']} GB)"))


def cmd_status(args):
    T = all_chunks(args.host_D, args.csum_D)
    done = done_set([args.out_file], args.b)
    print(f"{args.out_file}: {sum(t[:5] in done for t in T)}/{len(T)} chunks of the plan done")


def cmd_merge(args):
    seen, rows = set(), {}
    for fn in args.files:
        for r in C.read_jsonl(fn):
            k = (r["kind"], r["D"], r["basis"], r["p"], r["seed"])
            if k in seen:
                continue
            seen.add(k)
            bs = tuple(r.get("bs", (0, 1, 2, 4)))
            a = rows.setdefault((r["kind"], r["D"], r["p"], bs), dict(shots=0, corr=0, win=[0] * len(bs)))
            a["shots"] += r["shots"]; a["corr"] += r["fails_corr"]
            for j, b in enumerate(bs):
                a["win"][j] += r[f"fails_win_b{b}"]
    for (kind, D, p, bs), a in sorted(rows.items()):
        rel = ", ".join(f"b{b}: {w} ({w / max(a['corr'], 1):.3f})" for b, w in zip(bs, a["win"]))
        print(f"{kind:4} D={D:<2} p={p:g} shots {a['shots']}: full record {a['corr']}; windowed {rel}")


def cmd_selftest(args):
    import json
    ref_fn = os.path.join(C.KIT, "data", "window_selftest_ref.json")
    ref = json.load(open(ref_fn)) if os.path.exists(ref_fn) else {}
    ok = True
    got_all = {}
    for kind, D, b, p, seed, n in SELFTEST:
        c0 = time.process_time()
        r = run_chunk(kind, D, b, p, seed, n, (0, 1, 2, 4), None, 0)
        got = [r["fails_base"], r["fails_corr"]] + [r[f"fails_win_b{x}"] for x in (0, 1, 2, 4)]
        key = f"{kind}_D{D}_{b}"
        got_all[key] = got
        good = ref.get(key) == got
        ok &= good
        print(f"selftest window {key}: (base, corr, win b0 b1 b2 b4) = {got}, reference {ref.get(key)}, "
              f"{round(time.process_time() - c0)} cpu-s -> {'PASS' if good else 'FAIL'}", flush=True)
    if args.write_ref:
        C.save_json_atomic(ref_fn, got_all)
        print("wrote", ref_fn)
    print("window selftest", "PASS" if ok else "FAIL")


def main():
    ints = lambda s: [int(x) for x in s.split(",")] if s else []
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "status", "merge", "selftest"])
    ap.add_argument("--host-D", type=ints, default=[11, 13])
    ap.add_argument("--csum-D", type=ints, default=[9])
    ap.add_argument("--b", type=ints, default=[0, 2, 4, 6, 8], help="look-ahead values (rounds)")
    ap.add_argument("--out-file", default=os.path.join(C.KIT, "out", "window", "window.jsonl"))
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--mem-gb", type=float, default=4.0)
    ap.add_argument("--pause-below-gb", type=float, default=0)
    ap.add_argument("--shard")
    ap.add_argument("--max-chunks", type=int, default=0)
    ap.add_argument("--chunks", help="plan indices to consider, e.g. 0-3 or 5,9 (see ticket.py)")
    ap.add_argument("--dry-run", action="store_true", help="run: list what this shard would do, run nothing")
    ap.add_argument("--write-ref", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("files", nargs="*")
    args = ap.parse_args()
    dict(run=cmd_run, status=cmd_status, merge=cmd_merge, selftest=cmd_selftest)[args.cmd](args)


if __name__ == "__main__":
    main()
