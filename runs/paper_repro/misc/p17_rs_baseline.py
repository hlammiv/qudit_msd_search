"""Proven reduction in raw states per output of [[237,52,6]]_17 against two baselines:
  (a) qmsd.objective.standard_library(17)   (the baseline of PERFORMANCE.md: the known k = 1 codes only);
  (b) (a) plus the punctured Reed-Solomon family [[p-k, k, r_max-k+2]]_p, k = 1..r_max with d >= 2, which is the
      baseline of levelset_cost/ls_all.py (table `tab:levelsets`).
The candidate enters through qmsd.rigorous_curve.RigorousBoundCurve (exact weight-d count + Singleton tail, proven
upper bound on eps_out and lower bound on P_acc); "proved" is base cost / cost of the best protocol that may also use
the candidate with its pessimistic curve (rigorous_saving, mode "upper").  The library codes use exact curves.
For [[237,52,6]]_17 the exact A_6 = 147,856 (p17_d6_code.json) is used for L_6 as well (L_6 <= A_6), as in
PERFORMANCE.md, so only the proven side is recorded for it.

Supplement (no such sentence in main.tex): the same pair of numbers for [[296,65,6]]_19 from its exact weight-6
census (corr_bias/w6_296/bias296.json: A_6 = 133,830, L_6 = 15,064.3).

usage: PYTHONPATH=<repo> OMP_NUM_THREADS=1 python3 runs/paper_repro/misc/p17_rs_baseline.py [OUT.json]"""
import sys, os, json
from qmsd.objective import standard_library
from qmsd.protocol import CodeCurve, best_protocol
from qmsd.rs_family import rs_profile, rs_parameters, r_max_rs
from qmsd.rigorous_curve import RigorousBoundCurve, rigorous_saving

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
GRID = ((1e-2, 1e-30), (1e-3, 1e-30), (1e-2, 1e-15), (1e-3, 1e-15))


def rs_family(p):
    out = []
    for kk in range(1, r_max_rs(p) + 1):
        nn, _, dd = rs_parameters(p, kk)
        if dd >= 2: out.append(CodeCurve(f"[[{nn},{kk},{dd}]]_{p} RS", p, nn, kk, rs_profile(p, kk)))
    return out


def compare(cand, p):
    std = standard_library(p); rs = rs_family(p)
    for c in std:                                    # the k = 1 library names carry "?" for the distance; fill it in
        if "?" in c.name: c.name = c.name.replace("?", str(c.d))
    res = {"candidate": cand.name, "L_d_used": float(cand.L_d), "A_d": int(cand.A_d),
           "proven_threshold_lower_bound": float(cand.threshold_eps),
           "standard_library": [c.name for c in std], "reed_solomon_family": [c.name for c in rs], "baselines": {}}
    for label, base in (("standard_library", std), ("standard_library_plus_RS", std + rs)):
        rows = []
        for r in rigorous_saving(cand, base, grid=GRID)["rows"]:
            b = best_protocol(base, r["eps0"], r["target"], max_depth=5)
            assert abs(b.cost - r["base"]) <= 1e-9 * b.cost
            rows.append({"eps0": r["eps0"], "target": r["target"],
                         "base_cost": float(r["base"]), "base_protocol": [c.name for c in b.codes],
                         "base_eps_chain": [float(x) for x in b.eps],
                         "new_cost_proved": float(r["with_upper"]), "new_protocol": r["protocol_proved"],
                         "new_eps_chain_proved": r["eps_chain_proved"], "uses_candidate": r["uses_proved"],
                         "reaches_target_check": r["reaches_target_check"],
                         "saving_proved": float(r["saving_proved"])})
            x = rows[-1]
            print(f"{cand.name} | {label} | {x['eps0']:g} -> {x['target']:g} | base {x['base_cost']:.2f} "
                  f"{' -> '.join(x['base_protocol'])} | new {x['new_cost_proved']:.2f} {' -> '.join(x['new_protocol'])} | "
                  f"{x['saving_proved']:.3f}x", flush=True)
        res["baselines"][label] = rows
    return res


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "p17_rs_baseline.json")
    A17 = json.load(open(os.path.join(ROOT, "p17_d6_code.json")))["A_6"]; assert A17 == 147856
    c17 = RigorousBoundCurve("[[237,52,6]]_17", 17, 237, 52, 6, L_d=float(A17), A_d=A17)
    s19 = json.load(open(os.path.join(ROOT, "runs/paper_repro/corr_bias/w6_296/bias296.json")))["summary"]
    c19 = RigorousBoundCurve("[[296,65,6]]_19", 19, 296, 65, 6, L_d=float(s19["L_6_per_output"]), A_d=int(s19["A_6"]))
    res = {"grid": [list(g) for g in GRID], "cost": "raw magic states per output, prod n_i / (k_i P_acc_i)",
           "[[237,52,6]]_17": compare(c17, 17),
           "supplement_not_in_main_tex": {"[[296,65,6]]_19": compare(c19, 19)}}
    json.dump(res, open(out, "w"), indent=1); print("->", out)
