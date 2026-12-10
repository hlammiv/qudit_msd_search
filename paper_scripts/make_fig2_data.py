"""Fig. 2 data: proved raw-state cost per output vs target at p = 7, from eps0 = 1e-2 and 1e-3, for
(i) known p = 7 codes, (ii) + sphere [[1746,270,7]]_7 (proved curve), (iii) + paired cap [[592,94,8]]_7 (proved curve).
Magic states only (R -> inf), all three species raw for the sphere code. Run from the repo root:
Run from the repo root: PYTHONPATH=.:scratchpad python3 paper_scripts/make_fig2_data.py"""
import json, os, sys, numpy as np
sys.path.insert(0, "scratchpad")
from qmsd.objective import standard_library
from qmsd.protocol import best_protocol
from qmsd.rigorous_curve import from_census, RigorousBoundCurve
from w8_proved import upgrade
from paired_heavier import heavier_bounds
base = standard_library(7)
sphere = upgrade(from_census("runs/weighted/p7_m4_sphere_1746_270_7_census.json"), 402)[0]
c = json.load(open("runs/weighted/pc_census_w8_Y47a_exact.json")); assert c["part_ii_complete"]
paired = RigorousBoundCurve("[[592,94,8]]_7", 7, c["n"], c["k"], 8, float(c["L8_found"]), int(c["A8_found"]),
                            heavier=heavier_bounds(343 - c["k"] // 2, c["dprime_words"]))
out = {}
targets = [10.0 ** -t for t in np.arange(6, 40.01, 1.0)]
for eps0 in (1e-2, 1e-3):
    rows = []
    for t in targets:
        r = {"target": t}
        for name, lib, mode in (("known", base, "exact"), ("sphere", base + [sphere], "upper"), ("paired", base + [paired], "upper")):
            b = best_protocol(lib, eps0, t, max_depth=5, mode=mode) if mode != "exact" else best_protocol(lib, eps0, t, max_depth=5)
            r[name] = b and b.cost; r[name + "_codes"] = b and [x.name for x in b.codes]
        rows.append(r); print(eps0, f"{t:.0e}", {k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items() if not k.endswith("codes") and k != "target"}, flush=True)
    out[str(eps0)] = rows
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig2_data.json"), "w"), indent=1)
