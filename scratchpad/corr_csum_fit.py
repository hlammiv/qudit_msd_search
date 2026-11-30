"""Joint fit (csum_tick_fit.joint: weighted log-linear, shared p_th, >= 5 events, p_fail < 0.1) of the correlated CSUM /
two-patch memory sweep runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl: keys seq / base (= Pauli-frame decoder,
CSUM / memory) and cseq / cbase (= correlated).  python scratchpad/corr_csum_fit.py [Dmin] [file]"""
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
    Dmin = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    agg = load(sys.argv[2] if len(sys.argv) > 2 else "runs/surface/lenore_corr_csum_20261130/corr_csum_tick1.jsonl")
    for b in ("avg", "Z", "X"):
        print(b, f"D>={Dmin}", "frame", joint(agg, b, Dmin, ("seq", "base")), " corr", joint(agg, b, Dmin, ("cseq", "cbase")))
