"""Causality check of the correlated X<->Z decoder (2026-12-01, MEAS_DISTILL §5k item 3).

The correlated decoders (corr_host / corr_csum) reweight the main sector by ONE plain decode of the other sector over the whole
record, so the reweighting of an edge at round t may depend on other-sector syndrome from any later round.  Here the other
sector is decoded in sliding windows instead: for each commit round k (commit width 1), decode only the other-sector detectors
of rounds [k - b, k + b] (all others zeroed) and keep the traversed edges whose earlier detector is in round k.  The union
over k is the trace used for reweighting; the main sector is decoded as before.  b = look-ahead (and look-back) in rounds.
Same shots as the d = 4 sweeps (same seeds, so base and full-record corr reproduce lenore_corr_host_20261130 /
lenore_corr_csum_20261130), plus fails_win_b{b} for each b (b = 0: per-round decodes, the sensitivity control).
    PYTHONPATH=.:scratchpad python scratchpad/corr_window.py jobs out.jsonl"""
import json, os, sys, time
import numpy as np
from joblib import Parallel, delayed
import corr_host as CH, corr_csum as CC, corr_escape as CE
from primepower_msd.logical_csum import CsumExperiment
from primepower_msd.surface_zd import P_BUILD, PeelDecoder
from primepower_msd.zdsim import FrameSim

BS = (0, 1, 2, 4)


def det_rounds(circ):
    tags = [t.split()[-1] for t in circ.det_tags]
    R = max(int(t[1:]) for t in tags if t != "final") + 1
    return np.array([R if t == "final" else int(t[1:]) for t in tags]), R


class Window:
    def __init__(self, other: PeelDecoder, r_o, R):
        self.other, self.r_o, self.R = other, r_o, R

    def used(self, sig, b):
        out = set()
        for k in range(self.R + 1):
            m = (self.r_o >= k - b) & (self.r_o <= k + b)
            s = np.where(m, sig, 0)
            if not s.any():
                continue
            self.other.trace = []
            self.other.decode(s)
            for key, _ in self.other.trace:
                a, c = key
                t0 = self.r_o[a] if c == -1 else min(self.r_o[a], self.r_o[c])
                if t0 == k:
                    out.add(key)
            self.other.trace = None
        return out


def host_chunk(ctx, D, basis, p, shots, seed, d=4, chunk=5000):
    t = time.time()
    ex, sel_o, dem_o, J = ctx
    dec = PeelDecoder(ex.dem, p)
    cdec = CE.CorrGap(ex.dem, dem_o, J, p)
    r_all, R = det_rounds(ex.mem.circ)
    win = Window(PeelDecoder(dem_o, p), r_all[sel_o], R)
    rng = np.random.default_rng([seed, D, ord(basis)])
    f0 = f1 = 0; fw = {b: 0 for b in BS}; done = 0
    while done < shots:
        n = min(chunk, shots - done)
        sim = FrameSim(ex.mem.circ, n, rng).run(scale=p / P_BUILD)
        Dall = sim.detector_values()
        O = np.zeros(n, np.int64)
        for i, cf in ex.mem.obs:
            O += cf * sim.meas[:, i]
        O %= d
        for s in range(n):
            Dv, Do = Dall[s, ex.sel], Dall[s, sel_o]
            if not Dv.any():
                continue
            c0, _ = dec.decode(Dv)
            c1, _ = cdec.decode(Dv, Do)
            f0 += (O[s] + c0) % d != 0; f1 += (O[s] + c1) % d != 0
            for b in BS:
                cw, _ = cdec.decode(Dv, Do, used=win.used(Do, b))
                fw[b] += (O[s] + cw) % d != 0
        done += n
    return dict(fails_base=int(f0), fails_corr=int(f1), **{f"fails_win_b{b}": int(v) for b, v in fw.items()},
                rounds=int(R), seconds=round(time.time() - t, 1))


def csum_chunk(ex, decs, D, basis, p, shots, seed, csum, d=4, chunk=5000):
    t = time.time()
    base, cs = decs
    flip = (lambda c: c) if ex.sector == "X" else (lambda c: c[::-1])
    r_all, R = det_rounds(ex.mem.circ)
    win = Window(cs.c_src.other,
                 r_all[cs.sel_o], R)
    rng = np.random.default_rng([seed, D, ord(basis), int(csum)])
    f0 = f1 = 0; fw = {b: 0 for b in BS}; done = 0
    while done < shots:
        n = min(chunk, shots - done)
        sim = FrameSim(ex.mem.circ, n, rng).run(scale=p / P_BUILD)
        Dall = sim.detector_values()
        Dv, Do = Dall[:, ex.sel], Dall[:, cs.sel_o]
        O = []
        for o in ex.mem.obs_all:
            v = np.zeros(n, dtype=np.int64)
            for i, cf in o:
                v += cf * sim.meas[:, i]
            O.append(v % d)
        for s in range(n):
            if not Dv[s].any():
                continue
            bad = lambda c: any(((O[k][s] + c[k]) % d) != 0 for k in range(2))
            f0 += bad(base(Dv[s])); f1 += bad(flip(cs.decode(Dv[s], Do[s])))
            for b in BS:
                fw[b] += bad(flip(cs.decode(Dv[s], Do[s], used=win.used(Do[s], b))))
        done += n
    return dict(fails_base=int(f0), fails_corr=int(f1), **{f"fails_win_b{b}": int(v) for b, v in fw.items()},
                rounds=int(R), seconds=round(time.time() - t, 1))


def done_set(out):
    s = set()
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l); s.add((r["kind"], r["D"], r["basis"], r.get("csum"), r["p"], r["seed"]))
    return s


def batch(kind, D, b, cs, p, seeds, n, out, d=4):
    k = 0; ctx = ex = decs = None
    for seed in seeds:
        if (kind, D, b, cs, p, seed) in done_set(out):
            continue
        t = time.time()
        if kind == "host":
            ctx = ctx or CH.setup(D, d, b, 1.0)
            r = host_chunk(ctx, D, b, p, n, seed, d)
        else:
            if ex is None:
                ex = CsumExperiment(D, d, b, csum=cs, decoder="seq", tick_idle=1.0); decs = (ex.make_decoder(p), CC.CorrSeq(ex, p))
            r = csum_chunk(ex, decs, D, b, p, n, seed, cs, d)
        r.update(kind=kind, D=D, basis=b, csum=cs, p=p, shots=n, seed=seed, d=d, total_s=round(time.time() - t, 1))
        with open(out, "a") as f:
            f.write(json.dumps(r) + "\n")
        print(kind, D, b, cs, p, seed, "base", r["fails_base"], "corr", r["fails_corr"],
              "win", [r[f"fails_win_b{x}"] for x in BS], r["total_s"], "s", flush=True)
        k += 1
    return k


def tasks_all(Ds_host=(9, 7, 5), Ds_csum=(7, 5)):
    T = []
    for D in Ds_host:
        for p in (2e-3, 3e-3):
            for b in "ZX":
                nh = 100000 if p <= 2e-3 else 40000
                seeds = [1000 + k for k in range(nh // 20000)]
                T += [("host", D, b, None, p, seeds[i:i + 2], 20000) for i in range(0, len(seeds), 2)]
    for D in Ds_csum:
        for p in (2e-3, 3e-3):
            for b in "ZX":
                nc = 60000 if p <= 2e-3 else 20000
                seeds = [2000 + k for k in range(nc // 10000)]
                for cs in (True, False):
                    T += [("csum", D, b, cs, p, seeds[i:i + 2], 10000) for i in range(0, len(seeds), 2)]
    return T


if __name__ == "__main__":
    jobs, out = int(sys.argv[1]), sys.argv[2]
    T = tasks_all()
    if len(sys.argv) > 3 and sys.argv[3] == "smoke":
        T = [("host", 3, "Z", None, 3e-3, [1000], 4000), ("csum", 3, "X", True, 3e-3, [2000], 2000)]
    print("tasks", len(T), "done chunks", len(done_set(out)), flush=True)
    res = Parallel(n_jobs=jobs, batch_size=1)(delayed(batch)(*t, out) for t in T)
    print("done", sum(res), "chunks", flush=True)
