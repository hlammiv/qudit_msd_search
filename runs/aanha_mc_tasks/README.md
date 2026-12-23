# Monte Carlo guide part II, Aanha's results (Tasks A, B, C)

Results for docs/aanha_mc_guide2 (Nov 2026). Task A comes from TaskA_Summary.pdf (Nov 4, 2026, in this folder)
and its points are in taskA_points.json. Tasks B and C list the numbers reported to Hank in Nov 2026; the raw
sampler outputs for B and C were not kept. The weight 8 Stern search and bias script are in runs/stern_p7_w8.

## Task A, sampled thresholds of the six large codes

Dense sampler for the four codes at p of 19 and above, sparse geometric gap sampler for the two p = 7 codes.
Every run found zero failed outputs, so each sampled value is a lower bound on the threshold.
Rigorous thresholds are the values at the time (Nov 4, 2026).

| code | rigorous threshold | sampled threshold | ratio |
|---|---|---|---|
| [[296,65,6]]_19 | 3.61% | above 3.46% | above 0.96 |
| [[424,105,6]]_23 | 2.70% | above 2.43% | above 0.90 |
| [[666,175,6]]_29 | 1.85% | above 1.55% | above 0.84 |
| [[766,195,6]]_31 | 1.64% | above 1.35% | above 0.82 |
| [[1756,260,7]]_7 | 0.34% | above 0.70% | above 2.07 |
| [[1746,270,7]]_7 | 0.34% | above 0.70% | above 2.06 |

Sampler checks
- [[296,65,6]]_19 at 1%, 1e5 shots, acceptance 0.0514 +- 0.0007 against (0.99)^296 = 0.0511.
- [[424,105,6]]_23 at 1%, 2e6 shots, 28245 accepted, 0 failed outputs, 95% upper bound 1.0e-6.
- Bisection on [[296,65,6]]_19 over 0.5% to 5%: output error below input error at 1.58% and 2.81%; at 3.75%,
  119 accepted blocks and no failures, sign not three sigma clear within 1e7 shots. Interval 2.81% to 5%
  (the upper end is the starting limit, not a measurement).

Limits. Acceptance falls as (1 - eps)^n, so for the four codes at p of 19 and above the sampler stops near the
rigorous threshold. For the p = 7 codes the crossing lies above 0.7%. Closing the interval from above needs a
sampler that draws accepted patterns directly, or a much longer run.

## Task B, are the outputs of one block independent

- Same block routing, sampled: 6.2e-9 (22% error).
- Same block routing, exact over sorted subsets: 4.8e-9; bootstrap 4.8e-9 +- 1.3e-9.
- Shuffled routing: 95% upper bound 7e-7, consistent with the engine's 3e-21.
- The round two check rejects most clustered patterns.

## Task C, biased noise

Leading order output error relative to the uniform model (b = 0), under pair (split) bias.

| code | b = 0.5 | b = 0.9 | b = 1 | dephasing 1/sin^2 | lowest harmful +-1 weight |
|---|---|---|---|---|---|
| [[111,10,6]]_11 | 0.751 | 0.073 | 0 | 0.825 | 9 |
| [[1746,270,7]]_7 | 0.777 | 0.147 | 0 | 0.773 | |

- [[111,10,6]]_11 single power ratios: 0.705 at b = 0.5, 0.019 at b = 0.9, 0 at b = 1; effective distance
  under full bias is 9.
- [[296,65,6]]_19: no all equal harmful vector up to weight 7; eps kept at 3.5% with bounds only.
