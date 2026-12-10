"""Collect all results into summary.json and print the tables.  usage: summarize.py (from this dir)"""
import json, glob, math, os
D = os.path.dirname(os.path.abspath(__file__)); O = D + "/out"
ex = json.load(open(D + "/small_exact.json")); S = {"small": {}, "large": {}}
files = [f for f in glob.glob(O + "/small_*.json") + glob.glob(O + "/lenore_small/small_*.json") if "ckpt" not in f]
by = {}
for f in files:
    r = json.load(open(f)); by.setdefault((r["code"], str(r["eps"]), r["mode"]), []).append(r)
print("code eps mode | P_acc (exact) sigma | eps_out (exact) sigma")
for (c, e, m), rs in sorted(by.items()):
    if m == "direct":   # pool seeds
        N = sum(r["done"] for r in rs); A = sum(r["acc"] for r in rs); H = sum(r["H"] for r in rs); H2 = sum(r["H2"] for r in rs); k = rs[0]["k"]
        pa = A / N; pe = math.sqrt(pa * (1 - pa) / N); R = H / (k * A); v = (H2 - 2 * k * R * H + k * k * R * R * A) / N; re = math.sqrt(max(v, 0) / (N * (k * pa) ** 2))
        extra = {"shots": N, "accepted": A, "failed_outputs": H, "seeds": [r["seed"] for r in rs]}
    else:
        r = rs[0]; pa, pe, R, re = r["P_acc"], r["P_acc_err"], r["eps_out_avg"], r["eps_out_avg_err"]; extra = {"shots_per_weight": r["shots_per_weight"], "n_weights": r["n"]}
    x = ex[c]["exact"][e]; zp = (pa - x["engine_P_acc"]) / pe; zr = (R - x["engine_eps_out_avg"]) / re if re > 0 else float("nan")
    S["small"][f"{c} eps={e} {m}"] = dict(extra, P_acc=pa, P_acc_err=pe, P_acc_exact=x["engine_P_acc"], P_acc_sigma=zp,
                                          eps_out_avg=R, eps_out_avg_err=re, eps_out_exact=x["engine_eps_out_avg"], eps_out_sigma=zr)
    print(f"{c:14s} {e:5s} {m:6s} | {pa:.6g}±{pe:.2g} ({x['engine_P_acc']:.6g}) {zp:+.2f} | {R:.5g}±{re:.2g} ({x['engine_eps_out_avg']:.5g}) {zr:+.2f}")
for lab, n, e, tag in [("1746 (draw seed 407, runs/certify/mc_mats_1746.npz)", 1746, 0.007, "m1746_e0070"), ("1746s19 (draw seed 19, paper code)", 1746, 0.007, "m1746s19_e0070"), ("296_19", 296, 0.0375, "m296_e0375"), ("296_19", 296, 0.035, "m296_e0350")]:
    rs = [json.load(open(f)) for f in sorted(glob.glob(f"{O}/{tag}_s*.json")) if "ckpt" not in f]
    N = sum(r["shots"] for r in rs); A = sum(r["accepted"] for r in rs); fb = sum(r["failed_blocks"] for r in rs); exp = N * (1 - e) ** n
    S["large"][f"{lab} eps={e}"] = {"per_seed": [{"seed": r["seed"], "shots": r["shots"], "accepted": r["accepted"], "accepted_nonzero_error": r["accepted_nonzero_error"], "failed_blocks": r["failed_blocks"]} for r in rs],
        "shots": N, "accepted": A, "failed_blocks": fb, "failed_outputs": sum(r["failed_outputs"] for r in rs), "accepted_nonzero_error": sum(r["accepted_nonzero_error"] for r in rs),
        "expected_accepted_(1-eps)^n": exp, "pull": (A - exp) / math.sqrt(exp), "rule_of_three_95": 3 / A if fb == 0 else None, "exact_95_upper_zero_fail": 1 - 0.05 ** (1 / A) if fb == 0 else None}
    print(lab, e, json.dumps({k: v for k, v in S["large"][f"{lab} eps={e}"].items() if k != "per_seed"}))
gc = O + "/guide_seed_check.json"
if os.path.exists(gc): S["guide_4e5_seed_check_[[18,5,4]]_23"] = json.load(open(gc))
json.dump(S, open(D + "/summary.json", "w"), indent=1)
