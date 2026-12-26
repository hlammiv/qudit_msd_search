# Figure scripts for the prime-dimension MSD paper

| script | output | inputs |
|---|---|---|
| `make_fig1.py` | `fig1.pdf` (γ against block length n) | data in the script; `lit_points.json` is the sourced list of literature codes it was built from |
| `make_fig2_data.py` | `fig2_data.json` (proven cost against target) | `runs/weighted/pc_census_w8_Y47a_exact.json`, `qmsd/`, `scratchpad/w8_proved.py`, `scratchpad/paired_heavier.py` |
| `make_fig2.py` | `fig2.pdf` | `fig2_data.json` |

```
PYTHONPATH=.:scratchpad python3 paper_scripts/make_fig2_data.py
FIGDIR=out python3 paper_scripts/make_fig1.py     # PAPER_AUX=path/to/main.aux fills legend reference numbers
FIGDIR=out python3 paper_scripts/make_fig2.py
```
## Where each table comes from

Tables are named by their LaTeX labels. All paths are relative to the repository root.

| table | numbers | source |
|---|---|---|
| `tab:p7` | sphere codes at p = 7: γ, thresholds | `runs/weighted/sphere_thresholds.json` (`scratchpad/sphere_thresholds.py`), `runs/weighted/w89_proved.json`, catalog `imported-p7-n17{45,46,51,56}-*` |
| `tab:window` | E[N5], E[N6], P(N6 = 0), measured draws | `runs/paper_repro/misc/window_table.{py,json}` (law with 672 - k class columns; the table in `WEIGHTED_SUPPORTS.md` uses 402 columns at every k and differs in the last digit), `runs/certify/p7_k27{0,1}_seed*.json`; plane test: `runs/weighted/plane_sweep/summary.json` (k = 270), `plane_sweep_k271.jsonl` (k = 271) |
| `tab:paired` | A_8, L_8, thresholds | `runs/weighted/pc_census_w8_{Y47a,t45,t40}_exact.json`, `runs/weighted/proved_paired_cost.json` |
| `tab:m2` | punctured RM_p(r,2) codes, r, largest number L of outputs on a line, line bound r+2-L | `runs/paper_repro/misc/m2_line_bound.{py,json}`, catalog, `runs/m2_line_sweep/`, `runs/certify/w6_census_*.json`, `scratchpad/p31_distance/` ([[766,195,7]]_31) |
| `tab:rs` | Reed–Solomon family | `runs/coverage/rs_family_all.json` (`qmsd/rs_family.py`) |
| `tab:levelsets` | level-set codes, thresholds, reductions | `LEVEL_SETS.md`, `scratchpad/levelset_distance/` (d ≥ 25 at p = 13, d ≥ 72 at p = 19), `runs/paper_repro/misc/levelset_cost/` |
| `tab:lowAd` | A_d at fixed [[n,k,d]] | `runs/paper_repro/misc/` ([[215,28,5]]_3), `qutrit_Ad572.json`, `flagship_p5_d5_Ad.json`, `qmsd/data/performance/assess/optimized-*.json` |
| `tab:protocols` | protocols and costs behind the [[592,94,8]]_7 column of `tab:savings` | `runs/weighted/proved_paired_cost.json` (costs, last round), `scratchpad/species_cost.py` (full sequences) |
| `tab:savings` | proven reduction factors | `runs/weighted/proved_paired_cost.json`, `runs/weighted/w89_proved.json` |
| `tab:combined` | reduction in total cost against R | `runs/coverage/total_cost_w89.{json,log}`, `runs/coverage/total_cost_paired_proved_circuit.{json,log}` (`scratchpad/total_cost_paired_proved.py`) |
| `tab:mc` | thresholds and one-sided sampling | thresholds: `runs/certify/w6_census_{296_19,424_23,666_29}.json`, `runs/certify/w7_censusfree_766_31.json` (`runs/paper_repro/misc/m2_thresholds.py`); sampling: `runs/paper_repro/mc/summary.json` (1746, 296), `runs/mc_oneside/m2/` (424, 666, 766), `runs/mc_oneside/mc1756_s1{1..4}.json`, `runs/mc_oneside/paired592/` (592); expected accepted counts and pulls: `runs/paper_repro/mc/acceptance_pulls.{py,json}` |
| `tab:corr` | correlated outputs | `runs/paper_repro/corr_bias/` (`corr_w3`, `corr_mc`, `corr_round2`, seed 1); engine entry at the exact first-round error: `round1_exact.{py,json}` |
| `tab:bias` | bias ratios, effective distance | `runs/paper_repro/corr_bias/bias_table.json`, `w111.json`, `w6_296/bias296.json`; paired-cap rows: `runs/paper_repro/corr_bias/bias_paired.{py,json}` (`latex_rows_conj_single`: U^{-1} inputs made by x -> -x) |
| Sec. weight-8 census | N_8 ≈ 7,900 (range 7,700 to 8,000 over estimators and splits; ±1 form count 6) | `runs/paper_repro/misc/isd8/pool_two_searches.{py,json}` (second set: `runs/stern_p7_w8/`); range over estimators and splits, recapture fraction: `isd8/split_range.{py,json}`, `capture_recapture.json`, `incidence_estimators.json`; law values 27 and 7,904: `runs/paper_repro/misc/window_table.json` |

## Numbers quoted in the text

| where | number | source |
|---|---|---|
| sphere codes | threshold 0.250% of [[1746,270,6]]_7 | `runs/weighted/rigorous_savings.json` |
| sphere codes | 4.34x and 3.11x for [[1745,271,7]]_7 | `runs/weighted/censusfree_sphere_savings.json` |
| sphere codes | 1,197,504 line words | `runs/weighted/p7_m4_sphere_1756_260_mixed_w6_check.json` (`line_word_candidates`) |
| sphere codes | p = 11 test of the window law (3.67, 1.20 against 3.45, 0.96) | `scratchpad/routes/isd/runs/law_restricted_c13_s100.json`, `law_restricted_c14_s120.json` |
| sphere codes | about 100 gates per output; 26,559 gates | `CODE_METRICS.md`, `runs/coverage/total_cost_paired_proved_circuit.log` |
| paired caps | random caps of about 23 points | `runs/paper_repro/misc/random_caps.{py,json}` |
| paired caps | 46 or 47 points without swaps; 47 in 1,200 restarts with swaps | `runs/weighted/grow_Y_s{1..4}.log`; `runs/weighted/grow_Y_s1{1..4}.{log,json}` |
| paired caps | d' = 4, d'' >= 8 | `runs/weighted/pc_cert_{Y47a,t45,t40}.json` |
| paired caps | 6,058 gates per round; 117 to 179 gates per output | `WEIGHTED_SUPPORTS.md`, `runs/coverage/total_cost_paired_proved_circuit.log` |
| paired caps | 3.65x for [[2093,308,5]]_7 with raw U only | `runs/weighted/species_cost_w89.json` |
| m = 2 codes | draws at p = 19, k = 68 and k = 65 | `runs/m2_line_sweep/p19_k68.jsonl`, `p19_k65.jsonl` |
| m = 2 codes | 1.5 times at p = 17 | `runs/paper_repro/misc/p17_rs_baseline.json` |
| level sets | 5.2 million lines, 24 checks | `scratchpad/levelset_distance/lines13.json` |
| level sets | first use of the p = 17 code near 1e-150 | `runs/rm_m4/levelset_costs_deep.json` |
| small Reed-Muller codes | about 3,900 / 7,000 / 4,000 draws | `runs/coverage/p11_m2_k*.json`, `runs/coverage/small/`, `runs/coverage/small_lenore/` (p = 11, 13); `results_p3_m5*.json`, `results_p3_m6*.json`, `results_seed{1,2,3}.json` (p = 3) |
| small Reed-Muller codes | cyclic and BCH codes (29,000 puncture sets, d <= 2) and curve codes (all elliptic curves at p = 7, 11, 13; 14,406 genus-2 curves at p = 7) | `runs/paper_repro/misc/nonrm/` (`cyclic_probe_p{11,13}.json`, `bch_probe_p{11,13}.json`, `ag_probe.json`) |
| small Reed-Muller codes | open window k = 127 to 312 at p = 7 | `runs/paper_repro/misc/p7_window_lower.{py,json}`; k >= 313: `D_NEGATIVE_RESULT.md` |
| exact performance | c, thresholds, L_d against A_d/k | `qmsd/data/performance/*.json` (`avg.L_d` per output, `block.L_d` = A_d), `PERFORMANCE.md` |
| exact performance | 1.3x and 3x for [[2093,308,5]]_7 and [[1746,270,6]]_7 | `runs/weighted/rigorous_savings.json` |
| protocols | factors 4.4 to 7.8 at 1e-40 | `paper_scripts/fig2_data.json` |
| Monte Carlo | small-code runs | `runs/paper_repro/mc/summary.json` (`small`) |
| bias | [[7,1,3]]_7 and [[44,5,3]]_7 tests | `runs/paper_repro/corr_bias/bias7.json`, `test44.json` |
| Appendix A | span counts, W_5..W_9, candidate counts, sample checks | `runs/weighted/rm20_w7_classification.json`, `rm20_plane_macwilliams.json`, `rm20_w{8,9}_count_v2.json`, `rm20_w8_brute/`, `rm20_w{8,9}_sample_check.json` |
| Appendix A | bounds 9.5e16 and 1.1e20 | `runs/weighted/w89_proved.json` (`N8_bound`), `WEIGHTED_SUPPORTS.md` |

Large histograms use the compiled `dist_weightdist/core_c/dwq_coset` (build with `gcc -O3 -march=native -fopenmp`);
`qmsd/data/performance/hist/` is a cache that `qmsd/protocol.py` refills when empty.
