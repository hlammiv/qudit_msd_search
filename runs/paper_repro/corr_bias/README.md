# Reproduction: correlated outputs (table `tab:corr`) and biased and dephasing noise (table `tab:bias`)

Run from this directory with
`PYTHONPATH=../../..:. OMP_NUM_THREADS=1 nice -n 19 python3 <script>`.
Code ids as in `docs/aanha_mc_guide2/make_figures.py`: [[99,22,3]]_11 = imported-p11-n99-k22-1a07d37d9bc4,
[[10,1,4]]_11 = imported-p11-n10-k1-d1a8e54e759e, [[111,10,6]]_11 = imported-p11-n111-k10-51e7da182d60.

| script | output | what |
|---|---|---|
| corr_w3.py | corr_w3.json | all accepted weight-3 classes of [[99,22,3]]_11 + outputs flipped |
| corr_mc.py | corr_mc_seed{1,2,3}.npz/.log | 4e7 shots at eps=3%, residual output errors of every accepted block |
| corr_round2.py | corr_round2_seed{1,2,3}.json | round two [[10,1,4]]_11: exact C(22,10) enumeration (index order), bootstrap, random ordered choices, direct sim, pooled routing, engine f2 |
| corr_leading.py | corr_leading.json | seed-free: q per weight-3 class (index order) |
| corr_leading_ordered.py | corr_leading_ordered.json | which 5-output classes can contribute under random placement |
| bias7.py | bias7.json | [[7,1,3]]_7 exact (all favoured powers) + sampled at 3% |
| mitm.py | (module) | exhaustive MITM (full / +-1 / equal-coefficient modes) |
| test44.py | test44.json | MITM tests on the ten [[44,5,3]]_7 codes (weight-4 classes; +-1 vs brute force at w=3,4,5) |
| w111.py | w111.json | [[111,10,6]]_11: weight-6 classes; +-1 classes at w=6,7,8; equal-coefficient classes at w=9 |
| stern7.py | stern_ckpt/, stern7_d{19,407}.json | randomized Stern list of weight-7 class-block words of the two [[1746,270,7]]_7 draws (run on lenore, 3x20000 iterations per draw) |
| merge_stern.py | stern7_d19.json, stern7_d407.json | merge + check vs exhaustive census (draw 19: 46 classes, L7 = 193.2) |
| bias_table.py | bias_table.json (draw 19), bias_table_d407.json | `tab:bias` ratios (pair, single-power, dephasing) for every a0 |

Findings are summarised in the report to the caller (not repeated here). Key caveat: the census numbers in the
paper (46 weight-7 classes, L7 = 193) belong to sweep draw seed 19; `runs/certify/mc_mats_1746.npz` (the sampling
runs of `tab:mc`) is draw seed 407, a different [[1746,270,7]]_7 with fewer weight-7 classes (see stern7_d407.json).

| w6_296/classes296.py | w6_296/bias296.json | [[296,65,6]]_19: all 7435 weight-6 classes from the complete 381-bucket `w6_bucket` census (`w6_logs.tar.xz`), A_6 = 133830, L_6 = 15064.3, `tab:bias` row; reads `mc/work/runs/certify/mc_mats_296_19.npz`, rebuilt by `mc/mc_m2_mats.py` |

Table `tab:corr` uses seed 1 for the block statistics (26 contributing blocks, largest share 6.3 %); seeds 2 and 3 give 32 / 8.9 % and 27 / 6.3 %.

`bias_paired.py` -> `bias_paired.json`: `tab:bias` columns for the paired-cap codes [[592,94,8]]_7, [[596,90,8]]_7, [[606,80,8]]_7 from their complete weight-8 lists (rebuilt as in `scratchpad/census_paired_w8.py` with the exact part (ii) of `runs/weighted/mitm44/`); reproduces A_8 and L_8 of the paired-cap table; counts of +-c classes; single-power columns in two sign conventions for the U^{-1} hyperplane. Run from the repository root with `PYTHONPATH=.` (17 s)

`round1_exact.py` -> `round1_exact.json`: exact acceptance and average output error of [[99,22,3]]_11 at 3% from the weight
distributions of the row space of G0 (dimension 6) and of its 22 cosets h_i + C0 (1.3121e-5, against the sampled 1.32e-5),
and the second-round output error of independent inputs at that rate (6.2e-21, the engine entry of `tab:corr`). This needs
only the average output error, not the full curve of the code, which is not enumerable.
