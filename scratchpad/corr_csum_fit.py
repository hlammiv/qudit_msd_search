"""Joint fit (csum_tick_fit.joint: weighted log-linear, shared p_th, >= 5 events, p_fail < 0.1) of the correlated CSUM /
two-patch memory sweep runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl: keys seq / base (= Pauli-frame decoder,
CSUM / memory) and cseq / cbase (= correlated).
    python scratchpad/corr_csum_fit.py [Dmin] [pmax=P] [file ...]
Several files are pooled (the record refits pool the D = 5-11 sweep with lenore_corr_csum13_20261201/corr_csum13_tick1.jsonl);
pmax=P keeps only points with p <= P.  The four fits behind footprint_tick_proxy corr-fit=...:
    d7    = 7                                   (D = 5-11 file only; corr-host default)
    alld7 = 7 <both files>      alld9 = 9 <both files>      p3d9 = 9 pmax=3e-3 <both files>"""
import json, sys
from collections import defaultdict
sys.path.insert(0, "scratchpad")
from csum_tick_fit import joint

def load(path):
    agg = defaultdict(lambda: [0, 0])
    for l in open(path):
        r = json.loads(l)
        for dec, f in (("", r["fails_base"]), ("c", r["fails_corr"])):
            k = dec + ("seq" if r["csum"] else "base")
            for b in (r["basis"], "avg"):
                a = agg[(k, b, r["D"], r["p"])]; a[0] += f; a[1] += r["shots"]
    return agg

if __name__ == "__main__":
    args = sys.argv[1:]
    Dmin = int(args.pop(0)) if args and not args[0].startswith("pmax=") and args[0].isdigit() else 5
    pmax = float(args.pop(0)[5:]) if args and args[0].startswith("pmax=") else None
    files = args or ["runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl"]
    agg = defaultdict(lambda: [0, 0])
    for f in files:
        for k, (a, s) in load(f).items():
            if pmax is None or k[3] <= pmax * (1 + 1e-9):
                agg[k][0] += a; agg[k][1] += s
    for b in ("avg", "Z", "X"):
        print(b, f"D>={Dmin}", "frame", joint(agg, b, Dmin, ("seq", "base")), " corr", joint(agg, b, Dmin, ("cseq", "cbase")))
