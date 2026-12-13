"""T-state staging for the [[7,1,3]] s = 1 round (MEAS_DISTILL §5l, 2026-12-02).

The census (host_census) gives T zero duration and the footprint has no patches for the 14 T states.  Here every T is a
teleport: a state from storage is grown into a landing patch at the block distance D, one transversal CSUM couples it to
the block wire, the landing patch is measured, and the S-type correction is applied.  Model:

  * Production.  F factories (463 qudits each, the published d1=5 -> D=15 circuit) produce kept escaped states at one per Delta = t_in / F rounds
    (t_in from runs/surface/attempt_time.jsonl as in rate_footprint.py).  One output takes 15 states: the input and 14 T.
  * Storage.  N_store patches at distance D_s.  The round starts when N_store states (input included) are stored, and the
    remaining 15 - N_store arrive during the round at Delta intervals.  Max storage wait W = N_store Delta + tau_g.
  * Landing.  N_land patches at D (none if D_s = D: the T teleports straight from storage).  Growing D_s -> D takes
    tau_g = D rounds (0 if D_s = D) and can overlap the block's other gates.
  * T step on a block wire: tau_T rounds (1 CSUM + tau_T - 1 rounds of measurement, feed-forward and correction).  The
    teleport CSUM is charged like a gadget CSUM (q_gate), the rest as idle rounds (q_round).
  * Block faults: single-wire logical Paulis at every CSUM, T step, idle round (including waits for states), reset and
    readout, counted by the host_census frame simulation (Z-type exposures, as in the record; X-type reported).
  * Storage faults: q_store = 2 A (p/p_th)^((D_s+1)/2) / D_s per round (correlated single-patch host fit, both sectors)
    times W, added to the input error p_in and charged at c = 35 (order-2 worst case) in the cubic term.

Error per output = floor(staged exposures, D) + c p_in^3 + 35 [(p_in + p_s)^3 - p_in^3]; D = smallest odd D reaching
the target under the worst of the four corr refits (record convention).
Qudits = 8 x 2D^2 + N_store x 2 D_s^2 + N_land x 2D^2 + F x 463.

python scratchpad/t_staging.py [check|table]   (check: tau_T = 0, no storage -> the record D = 21 / 25;
  table: the final model of MEAS_DISTILL 5l, central and pessimistic fits, three layouts -> runs/meas_distill/t_staging_table.json)
"""
import itertools as it
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

from primepower_msd import host_census as HC

D4 = 4
TICKS_PER_ROUND = 10
FACTORY_Q = 463
HOST = dict(A=0.259, p_th=9.04e-3)                     # correlated single-patch host, D >= 7, both bases (corr_host_fit.py)
# X basis, (A_csum, A_mem, p_th, B) of p_fail = A x^n (1 + B x), x = p / p_th, n = (D+1)/2: Poisson fits with the low-p limit
# fixed (scratchpad/poisson_fits.py, paper RF-A1 / RF-D1, 2026-12-12).  Every set holds the D = 7-13 files, the run-kit D = 15
# CSUM points and the fixed-sampler D = 15 / 17 run (runkit/d17.py); the old-sampler runs enter at p_eff = 0.977 p, so p_th is at
# the nominal p.  alld7 is the fit of the footprint; alld9, p3d9, hi13 check the range in D and p; B capped at 10 (RF-D2).
FITS_X = {"alld7": (0.5231, 0.3624, 8.7645e-03, 4.105), "alld9": (0.3071, 0.1785, 8.8236e-03, 10.0),
          "p3d9": (0.3196, 0.2019, 8.7005e-03, 7.367), "hi13": (0.8649, 0.4628, 9.8930e-03, 10.0)}
# the same four sets refitted with B = 0 (no steepening; disfavored by the data, deviance +5 to +24): the paper's bound (RF-D3)
FITS_X_B0 = {"alld7": (0.8709, 0.6068, 8.2331e-03, 0.0), "alld9": (0.8165, 0.4812, 8.1117e-03, 0.0),
             "p3d9": (0.8535, 0.5398, 8.4018e-03, 0.0), "hi13": (3.9761, 2.1496, 9.8350e-03, 0.0)}


class fits_swapped:
    """with fits_swapped(FITS_X_B0) as fits: ... -- FITS_X temporarily replaced; yields the list of labels."""
    def __init__(self, new):
        self.new = dict(new)

    def __enter__(self):
        self.saved = dict(FITS_X); FITS_X.clear(); FITS_X.update(self.new)
        return list(self.new)

    def __exit__(self, *a):
        FITS_X.clear(); FITS_X.update(self.saved)


# was (before D = 17, p_th at the runs' effective p, scaled by 0.977 here): d7 (0.9088, 0.7267, 9.6276e-03, 2.118) = the old
# central fit (D = 7-11), alld7 (0.4769, 0.3617, 8.5448e-03, 2.828), alld9 (0.1559, 0.1046, 8.2963e-03, 10.866),
# p3d9 (0.1863, 0.1265, 8.0884e-03, 6.755)
# zdsim sampler (fixed 2026-12-11): 4% of DEP1 / 0.4% of DEP2 hits were the identity, so old runs saw 0.977 p.  Still applied to
# the host fit (HOST, old runs); the FITS_X above are already at the nominal p.
SAMPLER_PTH = 0.977
# attempts per kept input with the fixed sampler = (old / fixed cultivation acceptance, measured at every p: runs/cultivation
# cult_escape_e2e.jsonl vs e2e_fixed_20261213, par-hooks-f1-esc, same shots) x (old / fixed escape keep per cut, measured at 1e-3
# on the same seeds: runs/surface/fixesc_d4_20261212; at 7e-4 and 5e-4 its log is scaled by p / 1e-3, the offset being 0.023 p).
CULT_ACC_FIX = {1e-3: (4602897 / 16e6, 4541807 / 16e6), 7e-4: (4181268 / 1e7, 4143175 / 1e7), 5e-4: (10727421 / 2e7, 10656657 / 2e7)}
_KEEP_FIX = {0: (180376, 184892), 1: (169429, 173690), 2: (159050, 163239), 3: (148985, 152815), 4: (139636, 143523),
             5: (130560, 134362), 6: (121923, 125409), 7: (113868, 117144), 8: (106010, 109219), 9: (98221, 101254),
             10: (90225, 93330), 11: (82368, 85287), 12: (74337, 77004), 13: (66066, 68643)}   # (fixed, old) kept per cut
ESC_KEEP_FIX = {c: old / new for c, (new, old) in _KEEP_FIX.items()}


def att_fix(p, cut):
    old, new = CULT_ACC_FIX[p]
    return old / new * ESC_KEEP_FIX[cut] ** (p / 1e-3)


ATT_FIX_1e3 = {c: att_fix(1e-3, c) for c in ESC_KEEP_FIX}
# p, target: (escape cut, attempts per kept input A, p_in UL, c of the measured escape failures)
RECIPE = {(1e-3, 1e-10): (7, 36.9, 6.38e-5, 10.8), (1e-3, 1e-12): (9, 46.1, 2.28e-5, 5.1),
          (7e-4, 1e-10): (6, 11.5, 4.49e-5, 35.0), (5e-4, 1e-10): (6, 5.5, 1.59e-5, 35.0)}
# low p: correlated escape (run kit, runs/surface/runkit_20261211, scratchpad/pool_runkit_escape.py), cut 6 at the 90% UL; the
# failure-value mix was not dumped there, so c = 35 (order-2 worst case).  Was the old closed-window cut 7 at uniform c = 3.148.
ROOT = Path(__file__).resolve().parents[1]
T_ATT = {r["p"]: r for r in map(json.loads, open(ROOT / "runs/surface/attempt_time.jsonl"))}

# The sparse gadget: the network of seed 22, the least weighted staged exposure (Z + W_X x post-check X) of 200 sparse networks,
# immune to two-wire CSUM failures; 29 CSUMs (paper RF-A4 follow-up, 2026-12-12; scratchpad gadget_scan).  Was seed 0 (41 CSUMs,
# chosen on the Z-type census alone): same T-fault signature (all weight 1, 2 detected; 64 of 9 828 weight-3 patterns pass).
GADGET_SEED = 22
P, C, INPUTS = HC.gadget(D4, True, seed=GADGET_SEED, tries=1)
T_LAYERS = {C.zops[k] for k in C.zops if k != "inputs"}
LAZY = "eager" not in sys.argv[1:] or __name__ != "__main__"                       # lazy: a reset qudit is prepared one round before its first gate


def t_in(p, A):
    t = T_ATT[p]
    return A * (t["cult_mean_ticks"] + t["cult_accept"] * t["esc_mean_ticks"]) / TICKS_PER_ROUND


def staged_faults(Delta, N_store, N_land, tau_T, tau_g, deliver=False):
    """host_census.faults_logical with T steps and state arrivals.  States: m = 0 the input (stored, used at t = 0),
    m = 1..14 the T states in order of use; state m is in storage at avail(m)."""
    d, units = D4, range(1, D4)
    avail = lambda m: 0.0 if m < N_store else (m - N_store + 1) * Delta
    land = [0.0] * max(N_land, 1)
    free = defaultdict(float)
    last = {}
    F = []
    m = 1
    T_end = 0.0
    pending = set()                                               # reset but not yet used: prepared just in time (lazy)

    def idle(q, t_next):
        if q in last:
            k_prev, t_free = last[q]
            if t_free is None:
                return
            n = t_next - t_free
            if n > 0:
                for a in units:
                    F.append((k_prev, q, (0, a), n / (d - 1), "idle")); F.append((k_prev, q, (a, 0), n / (d - 1), "idle_x"))

    for k, op in enumerate(C.ops):
        name = op[0]
        if name == "CSUM":
            qs = [q for pair in op[1] for q in pair]
            s = max(free[q] + (1 if q in pending else 0) for q in qs)
            for q in qs:
                if q in pending:
                    pending.discard(q); last[q] = (last[q][0], s)
                for a in units:
                    F.append((k, q, (0, a), 1 / (d - 1), "gate")); F.append((k, q, (a, 0), 1 / (d - 1), "gate_x"))
                idle(q, s); last[q] = (k, s + 1); free[q] = s + 1
        elif name in ("F", "FD"):                                 # tau_F = 0 (frame tracking), as in the record
            for q in op[1]:
                if q in pending:
                    last[q] = (k, None); continue
                s = free[q]; idle(q, s); last[q] = (k, s)
        elif name == "R":
            for q in op[1]:
                s = free[q]
                for a in units:
                    F.append((k, q, (a, 0), 1 / (d - 1), "prep")); F.append((k, q, (0, a), 1 / (d - 1), "prep_z"))
                if LAZY:
                    last[q] = (k, None); pending.add(q)
                else:
                    last[q] = (k, s + 1); free[q] = s + 1
        elif name == "M":
            for q in op[1]:
                assert q not in pending
                s = free[q]; idle(q, s)
                kk, _ = last[q]
                for a in units:
                    F.append((kk, q, (a, 0), 1 / (d - 1), "meas"))
                last.pop(q, None); free[q] = s + 1
        elif name == "ZERR" and k in T_LAYERS:                    # one T per wire, earliest-free wire first
            for q in sorted(op[1], key=lambda q: free[q]):
                if tau_g > 0:                                     # grow into the next free landing patch
                    l = min(range(len(land)), key=lambda l: land[l])
                    ready = max(avail(m), land[l]) + tau_g
                else:
                    l, ready = None, avail(m)
                s = max(free[q], ready)
                idle(q, s)
                if tau_T > 0:
                    for a in units:                               # the teleport CSUM on the block wire
                        F.append((k, q, (0, a), 1 / (d - 1), "tgate")); F.append((k, q, (a, 0), 1 / (d - 1), "tgate_x"))
                    if tau_T > 1:
                        for a in units:
                            F.append((k, q, (0, a), (tau_T - 1) / (d - 1), "tidle"))
                            F.append((k, q, (a, 0), (tau_T - 1) / (d - 1), "tidle_x"))
                if l is not None:
                    land[l] = s + tau_T
                last[q] = (k, s + tau_T); free[q] = s + tau_T
                m += 1
        T_end = max([T_end] + list(free.values()))
    if not deliver:                                               # record convention: outputs idle until the gadget ends
        for q in list(last):
            idle(q, T_end)
    assert m == 15
    return F, T_end


def exposures(Delta, N_store, N_land, tau_T, tau_g):
    F, T_end = staged_faults(Delta, N_store, N_land, tau_T, tau_g)
    N, NZ, W = HC.census(C, INPUTS, D4, F)
    gate = NZ["gate"] + NZ["tgate"]
    rounds = NZ["idle"] + NZ["tidle"] + NZ["meas"] + NZ["prep"]
    xtype = sum(N.values()) - sum(NZ.values())
    return dict(gate=gate, rounds=rounds, xtype=xtype, T_end=T_end)


def scale(A, p_th, p, D, B=0.0):
    x = p / p_th
    return A * x ** ((D + 1) / 2) * (1 + B * x)


def floor(ex, p, D, fit):
    cs, bs, pt, B = FITS_X[fit]
    qr = scale(bs, pt, p, D, B) / (4 * D)
    qg = max(scale(cs, pt, p, D, B) - scale(bs, pt, p, D, B), 0.0) / 2 + qr
    return ex["gate"] * qg + ex["rounds"] * qr


def q_store(p, Ds):
    return 2 * scale(HOST["A"], HOST["p_th"] * SAMPLER_PTH, p, Ds) / Ds


def solve(p, target, F_fact, N_store, Ds, N_land, tau_T, Dmax=41):
    """Smallest odd D (record: worst over the four fits) and its qudits; Ds = None stores at D."""
    cut, A, p_in, c = RECIPE[(p, target)]
    Delta = t_in(p, A) / F_fact
    cache = {}
    for D in range(13, Dmax + 1, 2):
        ds = D if Ds is None else min(Ds, D)
        tau_g = 0 if ds == D else D
        key = tau_g
        if key not in cache:
            cache[key] = exposures(Delta, N_store, N_land if tau_g else 0, tau_T, tau_g)
        ex = cache[key]
        W = N_store * Delta + tau_g
        p_s = W * q_store(p, ds)
        cubic = c * p_in ** 3 + 35 * ((p_in + p_s) ** 3 - p_in ** 3)
        errs = {f: floor(ex, p, D, f) + cubic for f in FITS_X}
        if max(errs.values()) <= target:
            q = 8 * 2 * D * D + N_store * 2 * ds * ds + (N_land * 2 * D * D if tau_g else 0) + F_fact * FACTORY_Q
            period = max(15 * Delta, ex["T_end"])
            return dict(D=D, Ds=ds, qudits=q, err=max(errs.values()), err_central=errs["alld7"], p_s=p_s, period=period,
                        T_end=ex["T_end"], gate=ex["gate"], rounds=ex["rounds"], xtype=ex["xtype"], Delta=Delta)
    return None


# ---------------------------------------------------------------- final model (MEAS_DISTILL 5l, 2026-12-02)
K_CHECK = next(k for k, op in enumerate(C.ops) if op[0] == "M")   # readout of the check control: X faults after it are real


def x_infidelity(d=D4):
    """Mean 1 - |<T|X^a|T>|^2 over a != 0 on the gadget's magic state (the escaping carrier)."""
    import numpy as np
    from primepower_msd.cultivation import escaping_carrier, modulus
    psi = np.exp(2j * np.pi * np.array(escaping_carrier(d)) / modulus(d)) / np.sqrt(d)
    return float(np.mean([1 - abs(np.vdot(psi, np.roll(psi, a))) ** 2 for a in range(1, d)]))


W_X = x_infidelity()


def split_exposures(Delta, tau_T=2):
    """Staged gadget (one storage patch at D, output delivered when decoded): Z-type exposures plus the X-type ones whose
    fault sits after the check readout, weighted by W_X.  X faults before the check are projected by it (MEAS_DISTILL 5e)."""
    F, T_end = staged_faults(Delta, 1, 0, tau_T, 0, deliver=True)
    gate_c = ("gate", "tgate"); round_c = ("idle", "tidle", "meas", "prep")
    N, NZ, _ = HC.census(C, INPUTS, D4, F)
    post = [f for f in F if f[0] >= K_CHECK]
    Np, NZp, _ = HC.census(C, INPUTS, D4, post)
    xg = sum(Np[c] - NZp[c] for c in ("gate_x", "tgate_x"))
    xr = sum(Np[c] - NZp[c] for c in Np if c not in ("gate_x", "tgate_x"))
    return dict(gate=sum(NZ[c] for c in gate_c) + W_X * xg, rounds=sum(NZ[c] for c in round_c) + W_X * xr,
                z_gate=sum(NZ[c] for c in gate_c), z_rounds=sum(NZ[c] for c in round_c), xpost_gate=xg, xpost_rounds=xr,
                xpre=sum(N.values()) - sum(NZ.values()) - xg - xr, T_end=T_end)


# One-round inputs per p: (label, attempts per kept input A, p_in UL, c).  1e-3: correlated escape with the measured c.
# 7e-4 / 5e-4: correlated escape of the 2026-12-11 run kit (runs/surface/runkit_20261211, 2e6 cultivation shots and 1e7 clean
# frames per p; scratchpad/pool_runkit_escape.py) at the 90% UL, charged at c = 35 since its failure-value mix was not dumped.
# (Was: old closed-window cut 7, 11.4 / 1.0e-4 and 5.6 / 6.6e-5, uniform c = 3.148; same 1e-10 rows, no one-round 1e-12.)
INPUTS_P = {1e-3: [("corr cut 7", 36.9 * att_fix(1e-3, 7), 6.38e-5, 10.8), ("corr cut 9", 46.1 * att_fix(1e-3, 9), 2.28e-5, 5.1)],
            7e-4: [(f"corr cut {k}", A * att_fix(7e-4, k), q, 35.0) for k, A, q in ((6, 11.5, 4.49e-5), (7, 12.1, 3.32e-5),
                                                                 (8, 12.7, 2.89e-5), (9, 13.5, 2.35e-5), (10, 14.8, 2.01e-5))],
            5e-4: [(f"corr cut {k}", A * att_fix(5e-4, k), q, 35.0) for k, A, q in ((6, 5.5, 1.59e-5), (7, 5.7, 1.23e-5),
                                                                 (8, 5.8, 1.06e-5), (9, 6.1, 9.81e-6))]}
# A (attempts per kept input) times att_fix: the fixed-sampler attempts; p_in (90% UL of the escape failures) and c are the
# old-sampler values, which the fixed run does not exceed (cut 7: 9 failures vs 16 on the same seeds).
GRAFT_D = 15


def layout_tiles(layout, D, Delta):
    """Logical tiles of 2D^2: 8 block patches + 1 storage patch.  The S-type correction resource S^a|+> is prepared in the
    storage patch after its T state is consumed (D rounds) if that fits before the next state arrives, else one more tile.
    'transversal': patches couple by transversal CSUM (no routing); 'compact' / 'intermediate': lattice-surgery blocks with
    Litinski's tile counts 1.5 n + 3 and 2 n + 4 (A Game of Surface Codes, arXiv:1808.02892)."""
    n = 9 + (0 if 2 * D + 4 <= Delta else 1)
    return {"transversal": n, "compact": 1.5 * n + 3, "intermediate": 2 * n + 4}[layout]


def footprint(p, target, fits, layout="transversal", F_fact=1, ex_cache={}):
    """Smallest odd D whose worst error over `fits` meets the target with one [[7,1,3]] round; best input per p."""
    best = None
    for lab, A, p_in, c in INPUTS_P[p]:
        Delta = t_in(p, A) / F_fact
        key = (p, A, F_fact)
        if key not in ex_cache:
            ex_cache[key] = split_exposures(Delta)
        ex = ex_cache[key]
        for D in range(13, 45, 2):
            W = Delta + D + D                                       # wait in storage + growth from the D = 15 graft patch
            p_s = Delta * q_store(p, D) + D * q_store(p, GRAFT_D)
            cubic = c * p_in ** 3 + 35 * ((p_in + p_s) ** 3 - p_in ** 3)
            err = max(floor(ex, p, D, f) for f in fits) + cubic
            if err <= target:
                q = int(round(layout_tiles(layout, D, Delta) * 2 * D * D)) + F_fact * FACTORY_Q
                r = dict(p=p, target=target, input=lab, D=D, qudits=q, err=err, attempts=15 * A, period=max(15 * Delta, ex["T_end"]),
                         layout=layout, F=F_fact, p_s=p_s)
                if best is None or (q, r["attempts"]) < (best["qudits"], best["attempts"]):
                    best = r
                break
    return best


CENTRAL, ALL = ["alld7"], list(FITS_X)


if __name__ == "__main__" and "table" in sys.argv[1:]:
    ex = split_exposures(t_in(1e-3, 36.9))
    print(f"X^a infidelity on the carrier (d = 4): {W_X:.3f}; exposures: Z gate {ex['z_gate']:.2f} rounds {ex['z_rounds']:.2f}, "
          f"X after the check gate {ex['xpost_gate']:.2f} rounds {ex['xpost_rounds']:.2f}, X before (projected) {ex['xpre']:.2f}")
    rows = []
    for layout in ("transversal", "compact", "intermediate"):
        print(f"--- layout {layout}")
        for p, tgt in ((1e-3, 1e-10), (1e-3, 1e-12), (7e-4, 1e-10), (5e-4, 1e-10), (7e-4, 1e-12), (5e-4, 1e-12)):
            c_, w_ = footprint(p, tgt, CENTRAL, layout), footprint(p, tgt, ALL, layout)
            print(f"  p={p:.0e} {tgt:.0e}: central D={c_['D']} {c_['qudits']} q ({c_['input']}, {c_['attempts']:.0f} att, "
                  f"{c_['period']:.0f} rounds/out) | pessimistic D={w_['D']} {w_['qudits']} q")
            rows += [dict(c_, fits="central"), dict(w_, fits="worst")]
    json.dump(rows, open(ROOT / "runs/meas_distill/t_staging_table.json", "w"), indent=1)
    sys.exit()

if __name__ == "__main__":
    if "check" in sys.argv[1:]:
        for tgt in (1e-10, 1e-12):
            cut, A, p_in, c = RECIPE[(1e-3, tgt)]
            ex = exposures(1.0, 15, 0, 0, 0)
            D = next(D for D in range(13, 41, 2) if max(floor(ex, 1e-3, D, f) for f in FITS_X) + c * p_in ** 3 <= tgt)
            print(f"check {tgt:.0e}: exposures gate {ex['gate']:.3f} rounds {ex['rounds']:.3f} depth {ex['T_end']:.0f}"
                  f" -> D = {D} ({16 * D * D + 56} q with the 56-qudit factory)")
        sys.exit()
    out = open("runs/meas_distill/t_staging.jsonl", "w")
    for (p, tgt) in RECIPE:
        print(f"\n=== p = {p:.0e}, target {tgt:.0e} ===", flush=True)
        rows = []
        for F_fact, N_store, Ds, N_land, tau_T in it.product((1, 2, 4), (1, 4, 8, 15), (None, 15, 13, 11), (1, 2, 7), (2, 21)):
            if Ds is None and N_land != 1:
                continue                                          # storing at D: no landing patches
            r = solve(p, tgt, F_fact, N_store, Ds, N_land, tau_T)
            if r is None:
                continue
            r.update(p=p, target=tgt, F=F_fact, N_store=N_store, Ds_arg=Ds, N_land=N_land if r["Ds"] != r["D"] else 0, tau_T=tau_T)
            rows.append(r)
            out.write(json.dumps(r) + "\n"); out.flush()
        for tau_T in (2, 21):
            print(f"-- tau_T = {tau_T}: best qudits per factory count (D, storage, landing, period, exposures)")
            for F_fact in (1, 2, 4):
                cand = [r for r in rows if r["F"] == F_fact and r["tau_T"] == tau_T]
                if not cand:
                    print(f"   F={F_fact}: unreachable"); continue
                b = min(cand, key=lambda r: (r["qudits"], r["period"]))
                print(f"   F={F_fact}: {b['qudits']:6d} q  D={b['D']}  store {b['N_store']} x D_s={b['Ds']}  land {b['N_land']}  "
                      f"period {b['period']:.0f} rounds (round {b['T_end']:.0f})  gate {b['gate']:.2f} rounds {b['rounds']:.2f}  "
                      f"X-type {b['xtype']:.1f}  p_s {b['p_s']:.1e}  err {b['err']:.2e}", flush=True)
