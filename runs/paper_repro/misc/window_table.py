"""Table tab:window of the paper: expected numbers of weight-5 and weight-6 words on the class columns of the sphere
codes at p = 7 (m = 4, r = 7), from the random-word law
    E[N_w] = C(n_c, w) (p-1)^(w-1) / p^(c),   n_c = 672 - k class columns,   c = 291 - k checks on them,
(672 points in the output class, on which RM_7(7,4) has rank 291), and P(N_6 = 0) = exp(-E[N_6]) for Poisson counts.
The same law gives the weight-7 and weight-8 predictions at k = 270 quoted in the weight-8 section (27 and 7,904).
usage: python3 window_table.py  -> window_table.json"""
import json, math
p, N_class, rank_class = 7, 672, 291
def E(k, w): return math.comb(N_class - k, w) * (p - 1) ** (w - 1) / p ** (rank_class - k)
out = {"rows": [{"k": k, "n_c": N_class - k, "checks": rank_class - k, "E_N5": E(k, 5), "E_N6": E(k, 6),
                 "P_N6_zero": math.exp(-E(k, 6))} for k in range(269, 274)],
       "k270": {"E_N7": E(270, 7), "E_N8": E(270, 8)}}
print(json.dumps(out, indent=1)); json.dump(out, open("window_table.json", "w"), indent=1)
