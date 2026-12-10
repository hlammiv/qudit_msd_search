"""Correlated (two-sector) decoding of the Z_d surface-code HOST memory (single patch, D rounds, tick idle f), 2026-11-30.

surface_zd.Experiment decodes one detector sector (Z-basis memory: the X sector of the Z checks).  A depolarizing fault
X^a Z^b fires both sectors, so the other sector's decoded edges say where the faults were (Fowler-style correlated
matching, as corr_escape.CorrGap for the escape): decode the other sector with a plain peel decoder, reweight the main
sector's edges that share faults with the traversed ones (joint table from every Pauli of every noise location), decode the
main sector with the reweighted gap peel decoder.  Same shots for base (plain PeelDecoder, the record decoder of
zd_d4_tick*.jsonl), base-gap (PeelDecoder gap=True, the corr decoder without reweighting) and corr.

    PYTHONPATH=.:scratchpad python scratchpad/corr_host.py D basis p shots seed [tick] [out.jsonl]
"""
import json
import sys
import time

import numpy as np

from primepower_msd import surface_zd as SZ
from primepower_msd.surface_zd import P_BUILD, Experiment, PeelDecoder, build_dem, propagate_basis_sparse
from primepower_msd.zdsim import FrameSim
import corr_escape as CE


def setup(D, d, basis, tick):
    ex = Experiment(D, d, basis, tick_idle=tick)
    other = "Z" if ex.sector == "X" else "X"
    sel_o = np.nonzero(ex.mem.det_sector == other)[0]
    dem_o = build_dem(ex.mem, other)
    prop = propagate_basis_sparse(ex.mem)
    J = CE.joint_table(ex.mem, ex.sel, sel_o, None, ex.dem.edges, dem_o.edges, prop=prop)
    return ex, sel_o, dem_o, J


def run(D, basis, p, shots, seed, tick=1.0, d=4, chunk=5000, ctx=None):
    t = time.time()
    ex, sel_o, dem_o, J = ctx if ctx is not None else setup(D, d, basis, tick)
    t_setup = time.time() - t
    dec = PeelDecoder(ex.dem, p)
    decg = PeelDecoder(ex.dem, p, gap=True)
    cdec = CE.CorrGap(ex.dem, dem_o, J, p)
    rng = np.random.default_rng([seed, D, ord(basis)])
    f0 = fg = f1 = 0
    done = 0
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
            cg, _ = decg.decode(Dv)
            c1, _ = cdec.decode(Dv, Do)
            f0 += (O[s] + c0) % d != 0; fg += (O[s] + cg) % d != 0; f1 += (O[s] + c1) % d != 0
        done += n
    return dict(D=D, d=d, p=p, basis=basis, tick_idle=tick, shots=shots, seed=seed, fails_base=int(f0), fails_base_gap=int(fg),
                fails_corr=int(f1), changed_per_shot=float(np.mean(cdec.n_changed)) if cdec.n_changed else 0.0,
                joint_keys=len(J), seconds=round(time.time() - t, 1), setup_s=round(t_setup, 1))


if __name__ == "__main__":
    D, basis, p, shots, seed = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    tick = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
    r = run(D, basis, p, shots, seed, tick)
    print(json.dumps(r), flush=True)
    if len(sys.argv) > 7:
        open(sys.argv[7], "a").write(json.dumps(r) + "\n")
