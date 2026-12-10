"""Correlated escape at p = 5e-4 / 7e-4 (MEAS_DISTILL future-work item 3), sliced so several machines can share it.

The run is escape_keep_rules.py with EKR_CORR=1 (cultivation par-hooks-f1, escape one+gap-tick1-closed, d = 4), cut into
slices of 50 000 shots.  Slices 0.. hold the residual frames of cultivation, the rest clean frames; each slice runs in both
bases (Z, X) with seed 7000 + seed_off + k, and is saved as t{k}_{basis}.npz under the same directory name the original
driver uses, so the outputs of different machines (and of lenore's partial 5e-4 run) merge by copying files together.

    python runkit/escape.py selftest [--matcher fb]          # ~15 CPU-min per basis: 5 000 shots vs lenore's slice t2
    python runkit/escape.py prepare --p 5e-4                 # setup pickles (~3 CPU-min each, <1 GB), frames / manifest
    python runkit/escape.py status  --p 5e-4
    python runkit/escape.py run     --p 5e-4 --workers 8 [--shard 0/3] [--slices 2-40] [--max-slices 16] [--matcher fb]
    python runkit/escape.py merge   --p 5e-4 DIR [DIR ...] [--partial]
"""
import argparse
import hashlib
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _common as C  # noqa: E402  (sets threads, paths, cwd)

VARIANT, CFG, D, SLICE = "one+gap-tick1-closed", "par-hooks-f1", 4, 50_000
JOBS = {
    # lenore 2026-11-30: cultivation gave accepted 1 072 431, nontrivial 64 878 (slices t0, t1); 60 of 404 slices finished
    # there (t0..t29, both bases).  A later relaunch drew different frames (code synced in between), so the frame set is
    # frozen to the counts of the finished residual slices; every slice left is a clean-frame slice and never reads frames.
    "5e-4": dict(p=5e-4, seed_off=500_000, shots=2_000_000, n_clean=10_000_000, nch=16, priors="priors_d4_p5e-4_s0.npz",
                 frozen=dict(accepted=1_072_431, nontrivial=64_878, residual_slices=[0, 1], skip=list(range(30)), done_elsewhere="lenore t0..t29")),
    "7e-4": dict(p=7e-4, seed_off=700_000, shots=2_000_000, n_clean=10_000_000, nch=16, priors="priors_d4_p7e-4_s0.npz"),
}
DATA = os.path.join(C.KIT, "data")
CACHE = os.path.join(C.KIT, "cache")


def job(pstr):
    J = dict(JOBS[pstr])
    J["priors_path"] = os.path.join(DATA, J["priors"])
    J["ckname"] = (f"{VARIANT}_d{D}_p{J['p']:g}_s{J['seed_off']}_c{J['n_clean']}_pri-{J['priors'][:-4]}_corr")
    return J


def set_env(J, matcher="pymatching"):
    """The drivers read their settings from the environment at import: set it before importing them."""
    os.environ.update(EKR_D=str(D), EKR_CORR="1", EKR_PRIORS=J["priors_path"], EKR_SEED=str(J["seed_off"]),
                      EKR_SLICE=str(SLICE), CORR_CACHE=os.path.join(CACHE, "corr_cache"), EKR_MATCHER=matcher)


def outdir(args, J):
    return os.path.join(args.out, J["ckname"])


def manifest_path(args, J):
    return os.path.join(outdir(args, J), "manifest.json")


def frames_path(args, J):
    return os.path.join(outdir(args, J), "frames.npz")


def tasks_of(man):
    """[(k, n, residual?)] in the driver's order: residual-frame slices, then clean slices."""
    nt, nc = man["nontrivial"], man["n_clean"]
    T = [(k, min(SLICE, nt - i), True) for k, i in enumerate(range(0, nt, SLICE))]
    T += [(len(T) + j, min(SLICE, nc - i), False) for j, i in enumerate(range(0, nc, SLICE))]
    return T


def _cult(cfg, p, n, seed):
    from cult_escape_e2e import cult_chunk
    return cult_chunk(cfg, p, n, seed)


def _setup(basis, p):
    import corr_escape as CE
    t = time.process_time()
    CE.cached_setup(D, basis, p, VARIANT, os.environ["EKR_PRIORS"])
    return basis, round(time.process_time() - t), round(C.peak_rss_gb(), 2)


def cmd_prepare(args):
    J = job(args.p)
    set_env(J)
    assert os.path.exists(J["priors_path"]), f"missing {J['priors_path']} (ship runkit/data/ with the kit)"
    os.makedirs(outdir(args, J), exist_ok=True)
    print("building / loading the correlated setup for both bases (once per machine; ~3 CPU-min and <1 GB each)", flush=True)
    C.pool_map(_setup, [("Z", J["p"]), ("X", J["p"])], min(2, args.workers), args.mem_gb,
               on_result=lambda t, r: print("setup", r[0], "cpu s", r[1], "peak GB", r[2], flush=True))
    mp = manifest_path(args, J)
    if os.path.exists(mp):
        print("manifest exists:", mp, flush=True)
        return
    if "frozen" in J:
        fz = J["frozen"]
        man = dict(p=J["p"], seed_off=J["seed_off"], shots=J["shots"], n_clean=J["n_clean"], accepted=fz["accepted"],
                   nontrivial=fz["nontrivial"], frames=None, residual_external=fz["residual_slices"], skip_slices=fz["skip"],
                   note=f"residual slices done elsewhere ({fz['done_elsewhere']}); frame set frozen")
    else:
        import numpy as np
        from cult_escape_e2e import qudit_map
        nch = J["nch"]
        print(f"cultivation: {J['shots']} shots in {nch} chunks (seeds {1000 + J['seed_off']}..)", flush=True)
        res = {}
        C.pool_map(_cult, [(CFG, J["p"], J["shots"] // nch, 1000 + J["seed_off"] + k) for k in range(nch)], args.workers,
                   args.mem_gb, on_result=lambda t, r: (res.__setitem__(t[3], r), print("chunk", t[3], "accepted", r[0], flush=True)))
        res = [res[1000 + J["seed_off"] + k] for k in range(nch)]
        acc = sum(r[0] for r in res)
        Fc = np.concatenate([r[2] for r in res])
        F = np.zeros((len(Fc), 19, 2), dtype=np.int8)
        F[:, qudit_map(), :] = Fc
        C.save_npz_atomic(frames_path(args, J), frames=F, accepted=acc)
        h = hashlib.sha256(F.tobytes()).hexdigest()[:16]
        man = dict(p=J["p"], seed_off=J["seed_off"], shots=J["shots"], n_clean=J["n_clean"], accepted=int(acc),
                   nontrivial=int(len(F)), frames="frames.npz", frames_sha=h, residual_external=[])
        print("cultivation accepted", acc, "nontrivial", len(F), "frames sha", h, flush=True)
    man.update(C.host_info(), variant=VARIANT, cfg=CFG, slice=SLICE, priors=J["priors"])
    C.save_json_atomic(mp, man)
    print("wrote", mp, flush=True)


def load_manifest(args, J):
    import json
    mp = manifest_path(args, J)
    if not os.path.exists(mp):
        sys.exit(f"no manifest at {mp}: run `prepare --p {args.p}` first (or copy the manifest.json + frames.npz you were sent)")
    return json.load(open(mp))


def done_slices(d):
    if not os.path.isdir(d):
        return set()
    out = set()
    for fn in os.listdir(d):
        if fn.startswith("t") and fn.endswith(".npz") and ".tmp" not in fn:
            k, b = fn[1:-4].split("_")
            out.add((int(k), b))
    return out


_F = {}


def _slice(k, basis, n, residual, p, seed, frames_fn, out, matcher):
    """One (slice, basis): run_slice of escape_keep_rules (same code path as the original driver), saved atomically."""
    import numpy as np
    import escape_keep_rules as EKR
    t0, c0 = time.time(), time.process_time()
    frames = None
    if residual:
        if frames_fn not in _F:
            _F[frames_fn] = np.load(frames_fn)["frames"].astype(np.int64)
        frames = _F[frames_fn][k * SLICE:k * SLICE + n]
        assert len(frames) == n
    r = EKR.run_slice(VARIANT, basis, frames, n, p, seed)
    C.save_npz_atomic(os.path.join(out, f"t{k}_{basis}.npz"), **{f"a{c}": r[c] for c in range(len(r))})
    meta = dict(k=k, basis=basis, n=n, seed=seed, matcher=matcher, wall_s=round(time.time() - t0),
                cpu_s=round(time.process_time() - c0), peak_gb=round(C.peak_rss_gb(), 2), **C.host_info())
    C.save_json_atomic(os.path.join(out, f"t{k}_{basis}.json"), meta)
    return meta


def cmd_run(args):
    J = job(args.p)
    set_env(J, args.matcher)
    man = load_manifest(args, J)
    out = outdir(args, J)
    T = tasks_of(man)
    ext = set(man.get("residual_external", [])) | set(man.get("skip_slices", []))
    sel = set(C.parse_range(args.slices, len(T)))
    i, m = C.parse_shard(args.shard)
    done = done_slices(out)
    todo = [(k, b, n, res) for k, n, res in T if k in sel and k % m == i and k not in ext for b in "ZX" if (k, b) not in done]
    if args.max_slices:
        todo = todo[:2 * args.max_slices]
    print(f"{len(T)} slices x 2 bases; this shard {i}/{m}: {len(todo)} (slice, basis) jobs to run, "
          f"{len(done)} already in {out}", flush=True)
    if not todo or args.dry_run:
        if todo:
            print("first jobs:", ", ".join(f"t{k}_{b}" for k, b, _, _ in todo[:8]), "...")
        return
    frames_fn = frames_path(args, J) if man.get("frames") else None
    if any(res for _, _, _, res in todo):
        assert frames_fn and os.path.exists(frames_fn), "residual slices need frames.npz from prepare"
    import corr_escape as CE                      # make sure the setup pickles exist before the workers start
    for b in "ZX":
        CE.cached_setup(D, b, J["p"], VARIANT, J["priors_path"])
    prog = C.Progress(len(todo), f"escape {args.p}")
    tasks = [(k, b, n, res, J["p"], 7000 + J["seed_off"] + k, frames_fn, out, args.matcher) for k, b, n, res in todo]
    C.wait_for_memory(args.pause_below_gb)
    C.pool_map(_slice, tasks, args.workers, args.mem_gb,
               on_result=lambda t, r: prog.tick(f"t{r['k']}_{r['basis']} {r['cpu_s'] / 3600:.2f} cpu-h, peak {r['peak_gb']} GB"))


def cmd_status(args):
    J = job(args.p)
    out = outdir(args, J)
    man = load_manifest(args, J)
    T = tasks_of(man)
    done = done_slices(out)
    ext = set(man.get("residual_external", [])) | set(man.get("skip_slices", []))
    need = [(k, b) for k, _, _ in T for b in "ZX" if k not in ext]
    print(f"{out}: {len([x for x in need if x in done])}/{len(need)} (slice, basis) done here"
          + (f"; slices {min(ext)}-{max(ext)} were run elsewhere ({man.get('note', '')})" if ext else ""))


def cmd_merge(args):
    """Union of slice files over the given directories -> the escape_keep_rules json line (with the correlated rules)."""
    import json
    import numpy as np
    J = job(args.p)
    set_env(J)
    import escape_keep_rules as EKR
    from primepower_msd.graft_run import VARIANTS
    mans, files = [], {}
    for d in args.dirs:
        if os.path.isdir(os.path.join(d, J["ckname"])):      # accept the output root or the run directory itself
            d = os.path.join(d, J["ckname"])
        if os.path.exists(os.path.join(d, "manifest.json")):
            mans.append(json.load(open(os.path.join(d, "manifest.json"))))
        for kb in done_slices(d):
            files.setdefault(kb, os.path.join(d, f"t{kb[0]}_{kb[1]}.npz"))
    assert mans, "no manifest.json in the given directories"
    for mm in mans[1:]:
        for key in ("accepted", "nontrivial", "frames_sha", "seed_off", "n_clean"):
            assert mm.get(key) == mans[0].get(key), f"manifests disagree on {key}: different frame sets cannot be merged"
    man = mans[0]
    T = tasks_of(man)
    res_k = [k for k, _, r in T if r]
    miss_res = [(k, b) for k in res_k for b in "ZX" if (k, b) not in files]
    assert not miss_res, f"residual slices missing {miss_res}: every residual slice is needed (copy lenore's t0/t1 files here)"
    clean = [k for k, _, r in T if not r and (k, "Z") in files and (k, "X") in files]
    n_clean_all = sum(n for k, n, r in T if not r)
    if len(clean) < len(T) - len(res_k) and not args.partial:
        sys.exit(f"{len(clean)} of {len(T) - len(res_k)} clean slices present in both bases; pass --partial to analyse them anyway")
    ks = res_k + clean
    n_clean = sum(n for k, n, r in T if k in clean)
    ZX = []
    for b in "ZX":
        arrs = [np.load(files[(k, b)]) for k in ks]
        ZX.append([np.concatenate([a[f"a{c}"] for a in arrs]) for c in range(8)])
    Z, X = ZX
    acc, nt, shots = man["accepted"], man["nontrivial"], man["shots"]
    assert len(Z[0]) == nt + n_clean
    out = dict(config=CFG, variant=VARIANT, priors=J["priors"], p=J["p"], d=D, seed_off=J["seed_off"], shots=shots, accepted=acc,
               nontrivial=nt, n_clean=n_clean, n_clean_planned=n_clean_all, slices=len(ks), partial=len(clean) < len(T) - len(res_k),
               **EKR.analyse(Z[:4], X[:4], nt, acc, shots, n_clean))
    if VARIANTS[VARIANT].get("gap_window") in ("syndrome", "closed"):
        out["rules_syndrome_gap"] = EKR.analyse(Z[:3] + Z[4:5], X[:3] + X[4:5], nt, acc, shots, n_clean, EKR.SYN_CUTS, only_none=True)["rules"]
    Zc, Xc = Z[:2] + Z[5:8], X[:2] + X[5:8]
    out["corr"] = True
    out["corr_rules"] = EKR.analyse(Zc[:4], Xc[:4], nt, acc, shots, n_clean)["rules"]
    out["corr_rules_syndrome_gap"] = EKR.analyse(Zc[:3] + Zc[4:], Xc[:3] + Xc[4:], nt, acc, shots, n_clean, EKR.SYN_CUTS, only_none=True)["rules"]
    fn = args.json or os.path.join(args.out, f"escape_corr_p{args.p}.jsonl")
    C.append_jsonl(fn, out)
    for key in ("rules_syndrome_gap", "corr_rules_syndrome_gap"):
        r = out[key]["none:15,15"]
        print(f"{key:24s} cut 15: kept_res {r['kept_res']} fails_res {r['fails_res']} kept_clean {r['kept_clean']} "
              f"fails_clean {r['fails_clean']} p_total {r['p_total']} attempts/kept {r['attempts_per_kept']}")
    print("appended to", fn)


def _selftest_one(basis, matcher):
    import numpy as np
    import escape_keep_rules as EKR
    J = job("5e-4")
    c0 = time.process_time()
    r = EKR.run_slice(VARIANT, basis, None, 5000, J["p"], 7000 + J["seed_off"] + 2)
    return basis, [np.asarray(x) for x in r], round(time.process_time() - c0), round(C.peak_rss_gb(), 2)


def cmd_selftest(args):
    """First 5 000 shots of clean slice t2 at 5e-4 (one generator chunk, so identical to the first 5 000 rows of the full
    slice) against lenore's output: keep / cert / flips must agree exactly, gaps to float32 rounding."""
    import numpy as np
    J = job("5e-4")
    set_env(J, args.matcher)
    import corr_escape as CE
    for b in "ZX":
        CE.cached_setup(D, b, J["p"], VARIANT, J["priors_path"])
    ref = np.load(os.path.join(DATA, "ref_5e-4_t2_first5000.npz"))
    names = ["keep", "cert", "flip", "gap", "gap_syn", "flip_corr", "gap_corr", "gap_syn_corr"]
    ok_all = True

    def check(t, res):
        nonlocal ok_all
        b, r, cpu, peak = res
        bad = []
        for c, nm in enumerate(names):
            x, y = r[c], ref[f"{b}{c}"]
            same = np.array_equal(x, y) if x.dtype.kind in "bi" else np.allclose(x, y, atol=1e-3 if args.matcher == "fb" else 1e-5)
            if not same:
                bad.append(f"{nm} ({int((x != y).sum()) if x.dtype.kind in 'bi' else int((~np.isclose(x, y, atol=1e-3)).sum())} rows)")
        print(f"selftest escape basis {b}: kept {int(r[0].sum())}, {cpu} cpu-s, peak {peak} GB -> "
              + ("PASS" if not bad else "DIFFERS in " + ", ".join(bad)), flush=True)
        ok_all &= not bad
    C.pool_map(_selftest_one, [("Z", args.matcher), ("X", args.matcher)], min(2, args.workers), args.mem_gb, on_result=check)
    print("escape selftest", "PASS" if ok_all else "FAIL (with --matcher fb a few near-tie rows may differ; with pymatching nothing should)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["prepare", "run", "status", "merge", "selftest"])
    ap.add_argument("--p", default="5e-4", choices=sorted(JOBS))
    ap.add_argument("--out", default=os.path.join(C.KIT, "out", "escape"), help="output root (default runkit/out/escape)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--mem-gb", type=float, default=3.0, help="address-space cap per worker (GB); measured peak ~1 GB")
    ap.add_argument("--pause-below-gb", type=float, default=0, help="wait before starting while less memory is free")
    ap.add_argument("--shard", help="i/m: take slices with k %% m == i (split the run over m machines)")
    ap.add_argument("--slices", help="slice indices to consider, e.g. 2-60 or 5,9,12")
    ap.add_argument("--max-slices", type=int, default=0, help="stop after this many slices (both bases each)")
    ap.add_argument("--matcher", choices=["pymatching", "fb"], default="pymatching",
                    help="fb = fusion-blossom per-shot weights (~1.9x faster correlated decodes; needs pip install fusion-blossom)")
    ap.add_argument("--dry-run", action="store_true", help="run: list what this shard would do, run nothing")
    ap.add_argument("--partial", action="store_true", help="merge: analyse the clean slices present so far")
    ap.add_argument("--json", help="merge: output jsonl (default <out>/escape_corr_p<p>.jsonl)")
    ap.add_argument("dirs", nargs="*")
    args = ap.parse_args()
    C.cap_memory(0)
    dict(prepare=cmd_prepare, run=cmd_run, status=cmd_status, merge=cmd_merge, selftest=cmd_selftest)[args.cmd](args)


if __name__ == "__main__":
    main()
