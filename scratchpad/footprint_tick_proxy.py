"""Footprint with idle noise at every tick (proxy until the tick CSUM runs land): the single-patch fits of
runs/surface/zd_d4_tick{f}.jsonl replace HOST_Z4, and the CSUM / two-patch fits are rescaled by the same factors per basis
(A ratio, p_th ratio).  python scratchpad/footprint_tick_proxy.py f [cult=a,p_L] [footprint args...]
(f = 0: no host patch; cult=a,p_L replaces the 1e-3 cultivation input, e.g. the end-to-end cultivation -> escape numbers;
 e2e=p,attempts_per_kept,p_in replaces cultivation and escape at p by the end-to-end numbers;
 c713=c sets the W=3 coefficient of the [[7,1,3]] stages;
 csum-tick replaces the rescaled CSUM / two-patch fits by the measured tick-idle ones, scratchpad/csum_tick_fit.py D >= 5;
 corr-host (f = 1) replaces host, CSUM and two-patch memory by the correlated X<->Z decoder fits, D >= 7:
 scratchpad/corr_host.py (lenore_corr_host_20261130) and scratchpad/corr_csum_fit.py 7 (lenore_corr_csum_20261130));
 corr-fit=d7|alld7|alld9|p3d9 (with corr-host) swaps the CSUM / memory fit for one of the four D = 13 refits;
 record of 2026-12-01 = the worst D over the four:
   for f in d7 alld7 alld9 p3d9; do footprint_tick_proxy.py 1 e2e=1e-3,36.9,6.38e-5 c713=10.8 corr-host corr-fit=$f escape-gap census-sparse; done
   (10^-12: e2e=1e-3,46.1,2.28e-5 c713=5.1)"""
import sys

from primepower_msd import footprint as FP, host_census as HC

TICK = {  # f: (both-basis A, p_th), X basis (A, p_th) from surface_fit 4_tick{f}; untick X basis = (0.049, 7.2e-3) (zd_d4.jsonl)
    1.0: ((0.088, 5.42e-3), (0.0921, 5.46e-3)),
    0.1: ((0.054, 7.12e-3), (0.0591, 7.07e-3)),
}
f = float(sys.argv.pop(1))
if len(sys.argv) > 1 and sys.argv[1].startswith("cult="):
    a_c, p_c = map(float, sys.argv.pop(1)[5:].split(","))
    FP.CULT_D4[FP.CULT_KEY][1e-3] = (a_c, p_c)
while len(sys.argv) > 1 and sys.argv[1].startswith("e2e="):  # e2e=p,attempts,p_in: measured cultivation -> escape at p; p_in = p_out + escape floor
    p_e, att, p_c = map(float, sys.argv.pop(1)[4:].split(","))  # (p_out counts only residual-frame failures: add the floor on clean frames)
    FP.CULT_D4[FP.CULT_KEY][p_e] = (1 / att, p_c)
    FP.ESCAPE_Z4_GAP[p_e] = (0.0, 0.0)
while len(sys.argv) > 1 and sys.argv[1].startswith("c713="):   # c713=c: [[7,1,3]] W=3 coefficient for the measured input-error values
    c713 = float(sys.argv.pop(1)[5:])                             # (scratchpad/e2e_713_weighted.py; uniform d=4 value 3.148, order-2 inputs 35)
    from primepower_msd import msd_planner as _MP
    _MP.STAGES_D4[:] = [st[:4] + (c713,) + st[5:] if "[[7,1,3]]" in st[0] and st[3] == 3 else st for st in _MP.STAGES_D4]
(Ab, pb), (Ax, px) = TICK.get(f, ((FP.HOST_Z4["A"], FP.HOST_Z4["p_th"]), (0.049, 7.2e-3)))
ra_b, rp_b = Ab / FP.HOST_Z4["A"], pb / FP.HOST_Z4["p_th"]
ra_x, rp_x = Ax / 0.049, px / 7.2e-3
FP.HOST_Z4.update(A=Ab, p_th=pb)
for D_ in (FP.CSUM_Z4, FP.BASE2_Z4):
    D_.update(A=D_["A"] * ra_b, p_th=D_["p_th"] * rp_b)
for D_ in (HC.BASE2_X, HC.CSUM_X):
    D_.update(A=D_["A"] * ra_x, p_th=D_["p_th"] * rp_x)
CSUM_TICK = "csum-tick" in sys.argv[1:]
if CSUM_TICK:        # measured f=1 tick CSUM (seq) / two-patch memory (base), D = 5..13, joint fit with shared p_th (2026-11-29: + D=13)
    sys.argv.remove("csum-tick")
    assert f == 1.0, "csum-tick is the f = 1 measurement"
    FP.CSUM_Z4.update(A=0.715, p_th=5.80e-3); FP.BASE2_Z4.update(A=0.640, p_th=5.80e-3)
    HC.CSUM_X.update(A=0.738, p_th=5.84e-3); HC.BASE2_X.update(A=0.656, p_th=5.84e-3)
if "corr-host" in sys.argv[1:]:   # 2026-11-30: correlated decoder, same weighted fit as csum_tick_fit; frame-decoder control on the same
    sys.argv.remove("corr-host")  # CSUM shots gives seq 0.741 / base 0.641 / p_th 5.81e-3, reproducing csum-tick
    assert f == 1.0, "corr-host is the f = 1 measurement"
    FP.HOST_Z4.update(A=0.259, p_th=9.04e-3)
    FP.CSUM_Z4.update(A=1.527, p_th=9.70e-3); FP.BASE2_Z4.update(A=1.167, p_th=9.70e-3)
    HC.CSUM_X.update(A=1.120, p_th=9.10e-3); HC.BASE2_X.update(A=0.907, p_th=9.10e-3)
    CORR_FITS = {   # 2026-12-01 refits with D = 13 (scratchpad/corr_csum_fit.py, see its docstring): (CSUM, memory, p_th) avg; X basis
        "d7": ((1.527, 1.167, 9.70e-3), (1.120, 0.907, 9.10e-3)),
        "alld7": ((0.793, 0.580, 8.26e-3), (0.650, 0.501, 7.95e-3)),
        "alld9": ((0.335, 0.222, 7.20e-3), (0.288, 0.193, 6.97e-3)),
        "p3d9": ((0.842, 0.600, 8.67e-3), (0.525, 0.373, 7.87e-3)),
    }
    for a in [a for a in sys.argv[1:] if a.startswith("corr-fit=")]:   # record = worst D over the four fits (MEAS_DISTILL 5k)
        sys.argv.remove(a)
        (cs, bs, pt), (cx, bx, px) = CORR_FITS[a[9:]]
        FP.CSUM_Z4.update(A=cs, p_th=pt); FP.BASE2_Z4.update(A=bs, p_th=pt)
        HC.CSUM_X.update(A=cx, p_th=px); HC.BASE2_X.update(A=bx, p_th=px)
print(f"tick f={f}: HOST {FP.HOST_Z4}, CSUM {FP.CSUM_Z4}, BASE2_X {HC.BASE2_X}, CSUM_X {HC.CSUM_X}")
import textwrap
src = open(FP.__file__).read().split('if __name__ == "__main__":\n', 1)[1]
exec(textwrap.dedent(src), FP.__dict__)                 # footprint's CLI block, run against the patched constants
