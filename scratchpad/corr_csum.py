"""Correlated (two-sector) Pauli-frame decoding of the logical CSUM / two-patch memory (logical_csum model), 2026-11-30.

logical_csum.SequentialDecoder decodes the main sector's source patch, pushes the inferred faults' shadows through the
transversal layer onto the sink, and decodes the sink with a sink-only DEM.  Here both of those decoders are
corr_escape.CorrGap gap peel decoders, reweighted per shot by ONE plain decode of the other sector over both patches
(build_dem decomposes its cross-layer hyperedges into graphlike pieces): joint tables J_src (all faults) and J_snk
(sink-only faults, the faults dem_snk models) map the other sector's traversed edges to the main-sector edges they share
faults with.  csum=False (two independent memories over 2D rounds) runs through the same code (no shadows).
Same shots for base (SequentialDecoder, the record 'seq' decoder) and corr; a shot fails when either logical is wrong.

    PYTHONPATH=.:scratchpad python scratchpad/corr_csum.py D basis p shots seed csum(0|1) [tick] [out.jsonl]
"""
import dataclasses
import json
import sys
import time

import numpy as np

from primepower_msd.logical_csum import CsumExperiment, SequentialDecoder
from primepower_msd.surface_zd import P_BUILD, PeelDecoder, build_dem, propagate_basis_sparse
from primepower_msd.zdsim import FrameSim
import corr_escape as CE


SEQ_P_FREE = ("d", "pos_src", "pos_snk", "dem_src", "dem_snk", "shadow", "ambiguous", "n_shadow")


def csum_model(ex: CsumExperiment, p0: float = 3e-3) -> dict:
    """Everything CorrSeq needs that does not depend on p (DEMs at unit location probability, shadows, joint tables).  The
    expensive part of the setup (the basis-fault propagation); pickle it once per (D, basis, csum) and build CorrSeq for any p
    with CorrSeq(ex, p, model=...).  p0 only sets the throwaway decoders SequentialDecoder builds."""
    mem, sector = ex.mem, ex.sector
    sq = SequentialDecoder(mem, sector, p0)
    other = "Z" if sector == "X" else "X"
    sel_o = np.nonzero(mem.det_sector == other)[0]
    dem_o = build_dem(mem, other)
    sel = ex.sel
    prop = propagate_basis_sparse(mem)
    J_src = CE.joint_table(mem, sel[sq.pos_src], sel_o, None, sq.dem_src.edges, dem_o.edges, prop=prop)
    src, snk = (0, 1) if sector == "X" else (1, 0)
    snk_q = set(mem.data[snk] + mem.anc[snk])
    locs = [(k, kind, [q for q in qs if (set(q) if kind == "DEP2" else {q}) <= snk_q]) for k, kind, qs in mem.noise_locs]
    mem_snk = dataclasses.replace(mem, noise_locs=[l for l in locs if l[2]])
    J_snk = CE.joint_table(mem_snk, sel[sq.pos_snk], sel_o, None, sq.dem_snk.edges, dem_o.edges)
    return dict(seq={k: getattr(sq, k) for k in SEQ_P_FREE}, sel_o=sel_o, dem_o=dem_o, J_src=J_src, J_snk=J_snk)


class CorrSeq:
    def __init__(self, ex: CsumExperiment, p: float, matcher: str = "pymatching", model: dict | None = None):
        m = model if model is not None else csum_model(ex, p)
        sq = object.__new__(SequentialDecoder)            # the record 'seq' decoder at this p, from the p-free parts
        for k, v in m["seq"].items():
            setattr(sq, k, v)
        sq.dec_src, sq.dec_snk = PeelDecoder(sq.dem_src, p), PeelDecoder(sq.dem_snk, p)
        self.seq = sq
        self.d = sq.d
        self.sel_o = m["sel_o"]
        dem_o, J_src, J_snk = m["dem_o"], m["J_src"], m["J_snk"]
        Gap = CE.CorrGap if matcher == "pymatching" else __import__("corr_fb").CorrGapFB
        self.c_src = Gap(sq.dem_src, dem_o, J_src, p)
        self.c_snk = Gap(sq.dem_snk, dem_o, J_snk, p, other=self.c_src.other)   # one other-sector decode per shot
        self.nj = (len(J_src), len(J_snk))
        self.flip = ex.sector != "X"

    def base(self, sigma):
        """The plain record 'seq' decode in (control, target) order, as CsumExperiment.make_decoder."""
        c = self.seq.decode(sigma)
        return c[::-1] if self.flip else c

    def decode(self, sigma, sig_other, used=None):        # used: a precomputed other-sector edge set (corr_window)
        d, sq = self.d, self.seq
        used = self.c_src.other_used(sig_other) if used is None else used
        s_src = sigma[sq.pos_src]; s_snk = sigma[sq.pos_snk].copy()
        self.c_src.base.trace = []
        try:
            o_src, _ = self.c_src.decode(s_src, None, used)
            tr = self.c_src.base.trace
        finally:
            self.c_src.base.trace = None
        shift = 0
        for key, w in tr:
            sh = sq.shadow.get(key)
            if sh is None:
                continue
            vec, o = sh
            for j, v in vec:
                s_snk[j] = (s_snk[j] + w * v) % d
            shift += w * o
        o_snk, _ = self.c_snk.decode(s_snk, None, used)
        return o_src % d, (o_snk + shift) % d


def run(D, basis, p, shots, seed, csum=True, tick=1.0, d=4, chunk=5000, ex=None, decs=None):
    t = time.time()
    ex = ex if ex is not None else CsumExperiment(D, d, basis, csum=csum, decoder="seq", tick_idle=tick)
    base, cs = decs if decs is not None else (ex.make_decoder(p), CorrSeq(ex, p))   # decs: reuse (base, CorrSeq) across seeds
    flip = (lambda c: c) if ex.sector == "X" else (lambda c: c[::-1])     # (control, target) order, as make_decoder
    t_setup = time.time() - t
    rng = np.random.default_rng([seed, D, ord(basis), int(csum)])
    f0 = f1 = done = 0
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
            c0 = base(Dv[s]); c1 = flip(cs.decode(Dv[s], Do[s]))
            f0 += any(((O[k][s] + c0[k]) % d) != 0 for k in range(2))
            f1 += any(((O[k][s] + c1[k]) % d) != 0 for k in range(2))
        done += n
    return dict(D=D, d=d, p=p, basis=basis, csum=bool(csum), tick_idle=tick, shots=shots, seed=seed, fails_base=int(f0),
                fails_corr=int(f1), joint_keys=list(cs.nj), seconds=round(time.time() - t, 1), setup_s=round(t_setup, 1))


if __name__ == "__main__":
    D, basis, p, shots, seed, csum = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), bool(int(sys.argv[6]))
    tick = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
    r = run(D, basis, p, shots, seed, csum, tick)
    print(json.dumps(r), flush=True)
    if len(sys.argv) > 8:
        open(sys.argv[8], "a").write(json.dumps(r) + "\n")
