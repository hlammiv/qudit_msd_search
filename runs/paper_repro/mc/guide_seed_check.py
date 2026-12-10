"""Re-run the guide's exact MC call (qmsd.mc_distill.simulate, 4e5 shots, seed=1) for [[18,5,4]]_23, then the
same call with 200 other seeds to get the distribution of the P_acc pull at each eps, and the correlation
between eps points that share one seed (the guide reused seed=1 at every eps).  usage: guide_seed_check.py OUT.json"""
import sys, json, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from qmsd.mc_distill import simulate
from small_codes import codes
p, (G0, H1), _ = codes()["[[18,5,4]]_23"]
ex = json.load(open(__file__.rsplit("/", 1)[0] + "/small_exact.json"))["[[18,5,4]]_23"]["exact"]
E = [0.2, 0.1, 0.05, 0.02]
def pulls(seed):
    out = []
    for e in E:
        m = simulate(G0, H1, p, e, shots=400_000, seed=seed); pa = ex[str(e)]["engine_P_acc"]
        out.append((m["P_acc"] - pa) / np.sqrt(pa * (1 - pa) / 400_000))
    return out
s1 = pulls(1); print("seed 1 pulls", s1, flush=True)
P = np.array([pulls(s) for s in range(1000, 1200)])
res = {"seed1_pulls": s1, "eps": E, "mean": P.mean(0).tolist(), "std": P.std(0).tolist(),
       "frac_abs_ge_2.95_at_0.05": float((np.abs(P[:, 2]) >= 2.95).mean()), "corr": np.corrcoef(P.T).tolist(),
       "frac_any_of_4_abs_ge_2.95": float((np.abs(P) >= 2.95).any(1).mean())}
print(json.dumps(res, indent=1)); json.dump(res, open(sys.argv[1], "w"), indent=1)
