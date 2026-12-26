# paper_repro/misc — reproduction of individual numbers in the paper

Run with `PYTHONPATH=../../..:.` from this directory; all local jobs used
`nice -n 19`, `OMP_NUM_THREADS=1`, `ulimit -v 3000000`.

## (1) Table `tab:lowAd`, [[215,28,5]]_3: A_5 = 1104 (Ref.) -> 720 (this work) by a swap hill climb

Code: punctured RM_3(r=3, m=5), puncture set S (|S| = 28), dual RM_3(6,5); reference S from `qmsd.oracle`.

| file | what |
|---|---|
| `ref_check.py`, `ref_check.log` | `qmsd.structured_ad(jmax=4)` on the reference set: A_5 = 1104 (582 + 490 + 32 by span dim), 114 s |
| `certify215.py` | independent exact certificate: G0 from `qmsd.triorthogonal.build_triorthogonal_code` (reports full rank), then an exhaustive MITM over ALL words of ker G0 of weight 1..5 with exact integer syndrome keys (no flats, no hashing); `--mindist` adds `qmsd.mindist.min_dependent_columns` |
| `cert_ref.json` | reference set: weights 1..4 = 0, A_5 = 1104, mindist d = 5 (67 s) |
| `ad_engine215.py` | fast engine for the climb: all codewords with span dim <= 4 and survivor weight <= 6 (2-flats, 3-flats by exhaustive RM_3(2,3) table, 4-flats by vectorised exact MITM), giving exact A_5 deltas and weight-4 violations for all 28 x 215 swaps at once (validated: predicted = recomputed on random and best swaps; `kernel_words` = `structured_ad._mitm` on test flats) |
| `climb215.py` | tabu swap climb: best admissible swap by the span<=3 delta; every accepted swap must pass full rank and an exact weight<=4 MITM on the whole code (catches span-4/5 words); every new best is certified by the full weight-5 MITM (`certify215.weight_counts`) |
| `climb/run1_noj4check/` | first attempt WITHOUT the whole-code weight<=4 check: its third greedy swap reached A_5 = 946 but **d = 4** (two weight-4 words from span>=4 words) — a climb that only tracks low-span flats can silently drop the distance |
| `climb/climb_s{1,2,3}.json/.log` | the three climbs (seeds 1-3, tabu 10/6/15, 1.5 h each); `certified` lists every certified state |
| `pick_best.py` -> `best_215_28_5.json`, `near948_215_28_5.json` | best certified set; the certified set with the largest A_5 <= 948 |
| `cert_best.json`, `struct_best.json`, `cert_near948.json` | final independent checks of those sets |

**Result.** Reference reproduced (1104 by both structured_ad and the full MITM; the climb engine with span-4 words also
gives 1104 = 582+490+32, and its predicted swap deltas match recomputation). The swap climb goes far below 948 within
minutes: certified states along the way 1104 -> 992 -> 976 -> 900 -> 878 -> ... ; best after 3 x 1.5 h:
**A_5 = 720** (`best_215_28_5.json`): full rank, n=215, k=28, weights 1-4 = 0, A_5 = 720 by the full MITM
(`cert_best.json`), mindist d = 5, and structured_ad(jmax=4) = 720 (452 + 254 + 14 by span dim; `struct_best.json`),
so the span-5 tail is empty. A certified set with A_5 = 900 (<= 948) is `near948_215_28_5.json` / `cert_near948.json`.
Caveat: without a whole-code weight<=4 check the climb reaches A_5 = 946 at d = 4 (run1_noj4check).

## (2) Weight-8 capture-recapture for [[1746,270,7]]_7

`build_block1746.py` rebuilds the 402-column class block (rank 21) of the k = 270, seed-19 code exactly as
`scratchpad/routes/isd/build_instances.py` from the plane_sweep k = 270 **draw seed 19** record (the paper's code;
`runs/certify/p7_k270_seed19.json`). NOTE `runs/certify/mc_mats_1746.npz` is draw seed 407 (a different code); it only
coincides in G0 shape/rank and was not used. Check: the 46 weight-7 classes found here are identical (supports and
coefficients) to `runs/paper_repro/corr_bias/stern7_d19.json`.
`isd8/isd_fp.py` is a verbatim copy of `scratchpad/routes/isd/isd_fp.py`; `isd8/isd_census8.py` runs one Stern 2+2
search (z = 190, ell = 8, 3400 iterations) and records every distinct projective word of weight <= 8.
Two sets of 14 searches (seeds 1001-1014, 2001-2014) ran on lenore (`~/paper_repro_misc`, 6 procs, ~7 min each).
`isd8/capture_recapture.py` -> `isd8/capture_recapture.json`; `isd8/incidence_estimators.py` -> M0 MLE, Chao2,
random 14/14 splits (`isd8/incidence_estimators.json`). Per-search word lists: `isd8/out/s*.json`.

**Result (draw seed 19), one set of 28 searches.** Both halves found all 46 weight-7 classes (identical to stern7_d19.json);
no word of weight <= 6. Weight 8 within this set: n1 = 3859, n2 = 3941, m = 1977 -> N8 = 7,693 +- 85; 5,823 distinct.
Random-code law E8 = 7,904.

**Pooled result (the paper's numbers).** `isd8/pool_two_searches.py out ../../../stern_p7_w8` (from `misc/`: `cd isd8` first) pools these 5,823 classes with a second,
independent set of 28 Stern searches (`runs/stern_p7_w8/stern_w8_seed{1..28}.json`; full-code
coordinates, mapped to class-block columns with `class_cols` of block1746.npz and checked against H): both sets contain all
46 weight-7 classes; weight 8: n1 = 5823, n2 = 5682, m = 4188 -> N8 = 7,900 +- 33 (Chapman), 7,317 distinct, 3 classes with
all coefficients equal -> `isd8/pool_two_searches.json`. Of the 7,317 classes, 6 have all coefficients in {+1,-1} up to a
common scale (`pm1_form_w8` = 5 in set 1, 3 in set 2, 6 pooled; the 3 equal-coefficient classes are among them); all 6 are
accepted by the full code and act on 13 to 231 outputs (checked against `../mc/mc_mats_1746s19.npz`). None of the 46
weight-7 classes has this form.

No exact weight-8 count of this code exists in the repo: WEIGHTED_SUPPORTS.md only has the proved upper bound
N_8 <= 9.46e16 (block words <= 6 C(402,8), plus line and RM(20,4) completions); A_8(RM_7(20,4)) = 436 272 744 600 is
the count for the RM code, not for this code. Note the census counts block words only.

## (3) sdim P_acc for [[6,1,2]]_7 at eps = 1%

`pacc_mc_6_1_2.py` -> `pacc_6_1_2.json`. sdim is not installed (local, ~/.venv, lenore venv), so no rerun with sdim.

**Result.** Exact P_acc = 0.9417230 (engine record imported-p7-n6-k1, confirmed by brute force over F_7^6).
At 2e6 shots sigma = sqrt(P(1-P)/N) = 1.66e-4, so 0.94190 is +1.07 sigma: consistent. Independent numpy MC of the same
code-capacity model, 10 seeds x 2e6: mean 0.941758, seed-to-seed sd 1.71e-4 (range 0.94140-0.94198).

## (4) Proven thresholds of the m = 2 codes in `tab:mc`

`m2_thresholds.py` (run from the repo root) -> `runs/certify/w6_census_296_19.json` (exact weight-6 census of
[[296,65,6]]_19: threshold 3.607 %, census-free 3.596 %) and `runs/certify/w7_censusfree_766_31.json` ([[766,195,7]]_31,
census-free bound C(n,7)(p-1): 2.093 %). [[424,105,6]]_23 and [[666,175,6]]_29 are in `runs/certify/w6_census_*.json`.

## (5) Level-set reductions (`tab:levelsets`)

`levelset_cost/ls_all.py` -> `levelset_cost/ls_{11,13,17,19,23,29,31}.json`.

## p = 17 baseline with and without the Reed-Solomon family

`p17_rs_baseline.py` -> `p17_rs_baseline.json` (run from the repository root with `PYTHONPATH=.`): proven reduction of
[[237,52,6]]_17 against `standard_library(17)` (two k = 1 codes) and against the same library plus the Reed-Solomon
family k = 1..5 (the baseline of `levelset_cost/ls_all.py`), at 1e-2 and 1e-3 to 1e-30 and 1e-15, with both protocols
and their costs. 1e-2 -> 1e-30: 3.51x (300.66 / 85.64) without the family, 1.49x (25.07 / 16.88) with it. The file also
holds the same numbers for [[296,65,6]]_19, for which the paper makes no such statement.

## Further records for numbers in the text

- `window_table.py` -> `window_table.json`: `tab:window` from the random-word law with 672 - k class columns and 291 - k
  checks, and the law values 26.7 and 7,904 at weights 7 and 8 for k = 270.
- `isd8/split_range.py` -> `isd8/split_range.json` (run in `isd8/` as `python3 split_range.py out ../../../stern_p7_w8`):
  weight-8 class estimates from 14/14 splits of each set of 28 searches, the range of the estimators (7,675 to 7,934,
  quoted as about 7,700 to 8,000), and the fraction of one set's classes that the other set found, by capture count.
- `random_caps.py` -> `random_caps.json`: sizes of random greedy caps of AG(3,7), 21 to 27 points, mean 23.
- `p7_window_lower.py` -> `p7_window_lower.json`: machine check that every output set of the unweighted punctured
  RM_7(7,4) has d <= 18 (a weight-21 dual word on three parallel lines through three outputs), so gamma < 1 is
  impossible for k <= 126 and the open window is k = 127 to 312.
- `nonrm/` (own README): one-point codes on elliptic and genus-2 curves, and punctured cyclic codes of length p^2 - 1.

