"""Logical CSUM / two-patch memory at D = 17, and D = 15 again, with the FIXED FrameSim sampler (paper: harden the D = 21 point).

The footprint extrapolates the CSUM / memory fits (D <= 15 data, runs made with the pre-2026-12-11 sampler and corrected by
p_th x 0.977) to D = 19-21.  This run adds D = 17 (one distance past the data) and repeats D = 15 with the fixed sampler, so
the paper can check the D-scaling past the fitted range and replace the modeled sampler correction by a measured one.

Same chunks, decoders and json lines as runkit/csum.py (10 000 shots per chunk, base = 'seq', corr = correlated X<->Z),
in out/d17/d17.jsonl (every line there is from the fixed sampler; run refuses an old zdsim).  Seeds: D = 17 from 2000, D = 15 from 3000 (new shots, not the buggy-run seeds).

    python runkit/d17.py plan
    python runkit/d17.py selftest                     # the sampler in this copy must be the fixed one
    python runkit/d17.py run --workers 12 [--mem-gb 14] [--shard i/m]
    python runkit/d17.py status
    python runkit/csum.py merge runkit/out/d17/d17.jsonl
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402
import csum as CS  # noqa: E402

OUT = os.path.join(C.KIT, "out", "d17", "d17.jsonl")
# (D, p, chunks, bases, csum tiers).  Predicted correlated fails per 1e4 from the four fits (X basis):
#   D = 17: 4e-3 csum 6-14, memory 5-10; 3.5e-3 csum ~2-5.   D = 15: 3e-3 csum 1.3-2.3 (measured 2.5 X / 1.9 Z), 4e-3 15-29.
# Tier 1 = the D = 17 CSUM at 4e-3 (the key point); later tiers widen it.  Measured D = 15 cost 1.2-1.4 CPU-h per chunk;
# D = 17 is guessed at ~(17/15)^3 of that, ~1.9 CPU-h.
PLAN = [(17, 4e-3, 8, "XZ", (True,)),
        (15, 3e-3, 10, "X", (True,)), (15, 4e-3, 3, "X", (True,)),
        (17, 4e-3, 6, "XZ", (False,)),
        (17, 3.5e-3, 12, "X", (True,)),
        (15, 3e-3, 10, "X", (False,)), (15, 4e-3, 3, "X", (False,))]
SEED0 = {17: 2000, 15: 3000}


def all_chunks():
    T = []
    for D, p, n, bases, tiers in PLAN:
        for cs in tiers:
            for b in bases:
                T += [(D, b, cs, p, SEED0[D] + k) for k in range(n)]
    return T


def sampler_fixed():
    """True iff zdsim._rand_nonid in this copy never returns the identity (the 2026-12-11 fix)."""
    import numpy as np
    from primepower_msd.zdsim import FrameSim
    o = FrameSim.__new__(FrameSim)
    o.d, o.rng = 4, np.random.default_rng(1)
    v = o._rand_nonid(2, (2000, 7))
    return v.shape == (2000, 7, 2) and not np.any(np.all(v == 0, axis=-1))


def cmd_plan(args):
    T = all_chunks()
    cost = sum(1.9 if t[0] == 17 else 1.3 for t in T)
    print(f"{len(T)} chunks of 1e4 shots, ~{cost:.0f} CPU-h plus model builds (D = 17 ~80 CPU-min each, D = 15 ~53)")
    for D, p, n, bases, tiers in PLAN:
        print(f"  D={D} p={p:g} {n} chunks x bases {bases} x csum {tiers}")


def cmd_selftest(args):
    """Sampler check + a D = 5 smoke run.  The csum.py references were made with the old sampler, so the counts are compared
    statistically only (fixed sampler, 2026-12-12: (48, 18) and (151, 77) against (51, 14) and (146, 74))."""
    ok = sampler_fixed()
    print("sampler fixed:", ok)
    if not ok:
        sys.exit("this copy has the old zdsim sampler; refusing")
    for D, b, p, ref in CS.SELFTEST:
        got = CS._selftest_one(D, b, p, args.matcher)[0]
        z = max(abs(g - r) / max(r, 1) ** 0.5 for g, r in zip(got, ref))
        print(f"D={D} {b} p={p}: {got} vs old-sampler {ref} (max {z:.1f} sigma)", "PASS" if z < 4 else "FAIL", flush=True)


def cmd_run(args):
    if not sampler_fixed():
        sys.exit("this copy has the old zdsim sampler; refusing")
    os.makedirs(os.path.dirname(args.out_file), exist_ok=True)
    T = all_chunks()
    i, m = C.parse_shard(args.shard)
    done = CS.done_set([args.out_file])
    mine = [t for j, t in enumerate(T) if j % m == i and t not in done]
    print(f"{len(T)} chunks in the plan; shard {i}/{m}: {len(mine)} to run ({len(done)} done)", flush=True)
    missing = sorted({(D, b, cs) for D, b, cs, _, _ in mine if not os.path.exists(CS.model_path(D, b, cs))})
    if missing:
        print("building models", missing, flush=True)
        C.pool_map(CS.build_model, missing, min(len(missing), args.workers), args.mem_gb,
                   on_result=lambda t, r: print("model", r[:4], "cpu s", r[4], "peak GB", r[5], flush=True))
    tasks = [(D, b, cs, p, [seed], args.out_file, args.matcher, args.pause_below_gb) for D, b, cs, p, seed in mine]
    prog = C.Progress(len(mine), "d17")

    def report(t, recs):
        for r in recs:
            prog.tick(f"D{r['D']} {r['basis']} csum={r['csum']} p={r['p']} seed={r['seed']}: base {r['fails_base']} "
                      f"corr {r['fails_corr']} ({r['cpu_s'] / 3600:.2f} cpu-h, peak {r['peak_gb']} GB)")
    C.pool_map(CS.run_chunks, tasks, args.workers, args.mem_gb, on_result=report)


def cmd_status(args):
    T = all_chunks()
    done = CS.done_set([args.out_file])
    print(f"{args.out_file}: {sum(t in done for t in T)}/{len(T)} chunks done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["plan", "selftest", "run", "status"])
    ap.add_argument("--out-file", default=OUT)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--mem-gb", type=float, default=14.0, help="address-space cap per worker (GB); D = 15 passes 4 GB")
    ap.add_argument("--pause-below-gb", type=float, default=0)
    ap.add_argument("--shard", help="i/m")
    ap.add_argument("--matcher", choices=["pymatching", "fb"], default="pymatching")
    args = ap.parse_args()
    dict(plan=cmd_plan, selftest=cmd_selftest, run=cmd_run, status=cmd_status)[args.cmd](args)


if __name__ == "__main__":
    main()
