"""Acceptance check for the one-sided runs of table `tab:mc` and the text after it.

In every run no accepted block carried an error (accepted_nonzero_error = 0), so the accepted count N is the number
of error-free blocks, a binomial draw with probability (1-eps)^n per shot.  For each run this records the shots, eps,
n, N, the expected count shots * (1-eps)^n, the pull (N - expected)/sqrt(expected) (the binomial variance is
expected * (1 - (1-eps)^n), equal to expected to better than 1e-5 here), and the total chi-square = sum of pull^2
with its p-value for (number of runs) degrees of freedom (nothing is fitted).  The same test per seed is added.

Sources (per-seed counts are read from the run files, nothing is typed in):
  [[296,65,6]]_19 at 3.75% and 3.5%, [[1746,270,7]]_7 (sweep draw seed 19, the paper's code) at 0.7%:
      runs/paper_repro/mc/out/m296_e0375_s*.json, m296_e0350_s*.json, m1746s19_e0070_s*.json
  [[1756,260,7]]_7 at 0.7%:  runs/mc_oneside/mc1756_s1{1..4}.json
  [[424,105,6]]_23 at 4%, [[666,175,6]]_29 at 2.5%, [[766,195,7]]_31 at 2.4%:
      runs/mc_oneside/m2/mc*_s5*.json (local seeds) and runs/mc_oneside/m2/remote/*.ckpt.json (remote seeds; the
      checkpoints do not store eps, which is taken from the local result files of the same code, see run_local.sh).
  [[592,94,8]]_7 at 2.2%:  runs/mc_oneside/paired592/mc592_7_e0220_s{1,2,3}.json

usage: python3 runs/paper_repro/mc/acceptance_pulls.py [OUT.json]"""
import sys, os, json, glob, math
from scipy.stats import chi2, poisson

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
O = os.path.join(HERE, "out"); M = os.path.join(ROOT, "runs", "mc_oneside")
# label, n, eps as quoted, N as quoted in the paper, where quoted, result files, checkpoint-only files
RUNS = (("[[296,65,6]]_19", 296, 0.0375, 470, "tab:mc", f"{O}/m296_e0375_s*.json", None),
        ("[[424,105,6]]_23", 424, 0.04, 196, "tab:mc", f"{M}/m2/mc424_23_s*.json", f"{M}/m2/remote/mc424_23_s*.json.ckpt.json"),
        ("[[666,175,6]]_29", 666, 0.025, 231, "tab:mc", f"{M}/m2/mc666_29_s*.json", f"{M}/m2/remote/mc666_29_s*.json.ckpt.json"),
        ("[[766,195,7]]_31", 766, 0.024, 213, "tab:mc", f"{M}/m2/mc766_31_s*.json", f"{M}/m2/remote/mc766_31_s*.json.ckpt.json"),
        ("[[1746,270,7]]_7", 1746, 0.007, 461, "tab:mc", f"{O}/m1746s19_e0070_s*.json", None),
        ("[[1756,260,7]]_7", 1756, 0.007, 764, "tab:mc", f"{M}/mc1756_s*.json", None),
        ("[[592,94,8]]_7", 592, 0.022, 403, "tab:mc", f"{M}/paired592/mc592_7_e0220_s?.json", None),
        ("[[296,65,6]]_19", 296, 0.035, 20887, "text after tab:mc", f"{O}/m296_e0350_s*.json", None))


def load(n, eps, res_glob, ckpt_glob):
    seeds = []
    for f in sorted(glob.glob(res_glob)):
        if f.endswith(".ckpt.json"): continue
        r = json.load(open(f)); assert r["n"] == n and abs(r["eps"] - eps) < 1e-12, f
        seeds.append({"file": os.path.relpath(f, ROOT), "seed": r["seed"], "shots": int(r["shots"]), "accepted": r["accepted"],
                      "accepted_nonzero_error": r["accepted_nonzero_error"], "failed_blocks": r["failed_blocks"], "eps_from": "result file"})
    for f in sorted(glob.glob(ckpt_glob)) if ckpt_glob else ():
        r = json.load(open(f))
        seeds.append({"file": os.path.relpath(f, ROOT), "seed": r["seed"], "shots": int(r["done"]), "accepted": r["acc"],
                      "accepted_nonzero_error": r["acc_nonzero"], "failed_blocks": r["blk"], "eps_from": "local result files of the same code"})
    return seeds


def pull(N, exp): return (N - exp) / math.sqrt(exp)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "acceptance_pulls.json")
    rows = []; chi = 0.0; chi_seed = 0.0; nseed = 0
    print(f"{'code':18s} {'eps':>7s} {'n':>5s} {'seeds':>5s} {'shots':>10s} {'N':>6s} {'expected':>9s} {'pull':>6s}")
    for lab, n, eps, Nq, where, rg, cg in RUNS:
        seeds = load(n, eps, rg, cg); q = (1 - eps) ** n
        shots = sum(s["shots"] for s in seeds); N = sum(s["accepted"] for s in seeds); exp = shots * q
        assert N == Nq, (lab, N, Nq)                                             # the count quoted in the paper
        assert sum(s["accepted_nonzero_error"] for s in seeds) == 0 and sum(s["failed_blocks"] for s in seeds) == 0
        for s in seeds:
            s["expected"] = s["shots"] * q; s["pull"] = pull(s["accepted"], s["expected"])
            chi_seed += s["pull"] ** 2; nseed += 1
        pl = pull(N, exp); chi += pl ** 2
        # exact two-sided Poisson tail (twice the smaller one-sided tail, capped at 1)
        p2 = min(1.0, 2 * min(poisson.cdf(N, exp), poisson.sf(N - 1, exp)))
        rows.append({"code": lab, "quoted_in": where, "n": n, "eps": eps, "seeds": len(seeds), "shots": shots,
                     "accepted_N": N, "acceptance_probability_(1-eps)^n": q, "expected": exp, "pull": pl,
                     "pull_binomial_variance": (N - exp) / math.sqrt(exp * (1 - q)), "poisson_two_sided_p": p2,
                     "accepted_nonzero_error": 0, "failed_blocks": 0, "rule_of_three_95": 3 / N, "per_seed": seeds})
        print(f"{lab:18s} {eps:7.4f} {n:5d} {len(seeds):5d} {shots:10.4g} {N:6d} {exp:9.1f} {pl:+6.2f}")
    res = {"runs": rows,
           "chi_square": chi, "dof": len(rows), "p_value": float(chi2.sf(chi, len(rows))),
           "chi_square_tab_mc_only": sum(r["pull"] ** 2 for r in rows if r["quoted_in"] == "tab:mc"),
           "per_seed_chi_square": chi_seed, "per_seed_dof": nseed, "per_seed_p_value": float(chi2.sf(chi_seed, nseed)),
           "pooled_all_runs": {"accepted": sum(r["accepted_N"] for r in rows), "expected": sum(r["expected"] for r in rows)}}
    res["dof_tab_mc_only"] = sum(r["quoted_in"] == "tab:mc" for r in rows)
    res["p_value_tab_mc_only"] = float(chi2.sf(res["chi_square_tab_mc_only"], res["dof_tab_mc_only"]))
    res["pooled_all_runs"]["pull"] = pull(res["pooled_all_runs"]["accepted"], res["pooled_all_runs"]["expected"])
    json.dump(res, open(out, "w"), indent=1)
    print(f"chi-square {chi:.2f} on {len(rows)} runs, p = {res['p_value']:.3f}   (tab:mc only: {res['chi_square_tab_mc_only']:.2f} on "
          f"{res['dof_tab_mc_only']}, p = {res['p_value_tab_mc_only']:.3f})")
    print(f"per seed: chi-square {chi_seed:.2f} on {nseed} seeds, p = {res['per_seed_p_value']:.3f};  all runs pooled: "
          f"{res['pooled_all_runs']['accepted']} vs {res['pooled_all_runs']['expected']:.1f}, pull {res['pooled_all_runs']['pull']:+.2f}")
    print("->", out)
