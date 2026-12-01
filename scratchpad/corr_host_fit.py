"""Fit of the correlated single-patch host sweep (runs/surface/lenore_corr_host_20261130/corr_host_tick1.jsonl, corr_host.py):
p_L = A (p/p_th)^((D+1)/2), primepower_msd.surface_fit.fit (weighted log-linear, fails >= 5, p_fail < 0.1), both bases pooled
('both') or per basis, D >= Dmin.  Keys: base (plain PeelDecoder, the record decoder), base_gap, corr.
footprint_tick_proxy corr-host uses corr, D >= 7, both bases.
    python scratchpad/corr_host_fit.py [Dmin] [file]"""
import json, sys
from collections import defaultdict
sys.path.insert(0, ".")
from primepower_msd.surface_fit import fit

Dmin = int(sys.argv[1]) if len(sys.argv) > 1 else 7
path = sys.argv[2] if len(sys.argv) > 2 else "runs/surface/lenore_corr_host_20261130/corr_host_tick1.jsonl"
agg = {k: defaultdict(lambda: [0, 0]) for k in ("base", "base_gap", "corr")}
for l in open(path):
    r = json.loads(l)
    if "fails_base_gap" not in r or r["D"] < Dmin:
        continue
    for k in agg:
        for b in (r["basis"], "both"):
            a = agg[k][(b, r["D"], r["p"])]; a[0] += r["fails_" + k]; a[1] += r["shots"]
for k, pts in agg.items():
    print(k, f"D>={Dmin}", {b: fit(pts, b) for b in ("both", "Z", "X")})
