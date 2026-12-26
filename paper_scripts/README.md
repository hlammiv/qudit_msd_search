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
| `tab:window` | E[N5], E[N6], P(N6 = 0), measured draws | `WEIGHTED_SUPPORTS.md` (window law), `runs/certify/p7_k27{0,1}_seed*.json` |
| `tab:paired` | A_8, L_8, thresholds | `runs/weighted/pc_census_w8_{Y47a,t45,t40}_exact.json`, `runs/weighted/proved_paired_cost.json` |
| `tab:m2` | punctured RM_p(r,2) codes, r, largest number L of outputs on a line, line bound r+2-L | `runs/paper_repro/misc/m2_line_bound.{py,json}`, catalog, `runs/m2_line_sweep/`, `runs/certify/w6_census_*.json`, `scratchpad/p31_distance/` ([[766,195,7]]_31) |
| `tab:rs` | Reed–Solomon family | `runs/coverage/rs_family_all.json` (`qmsd/rs_family.py`) |
| `tab:levelsets` | level-set codes, thresholds, reductions | `LEVEL_SETS.md`, `scratchpad/levelset_distance/` (d ≥ 25 at p = 13, d ≥ 72 at p = 19), `runs/paper_repro/misc/levelset_cost/` |
| `tab:lowAd` | A_d at fixed [[n,k,d]] | `runs/paper_repro/misc/` ([[215,28,5]]_3), `qutrit_Ad572.json`, `flagship_p5_d5_Ad.json`, `qmsd/data/performance/assess/optimized-*.json` |
| `tab:protocols` | protocols and costs behind the [[592,94,8]]_7 column of `tab:savings` | `runs/weighted/proved_paired_cost.json` (costs, last round), `scratchpad/species_cost.py` (full sequences) |
| `tab:savings` | proven reduction factors | `runs/weighted/proved_paired_cost.json`, `runs/weighted/w89_proved.json` |
| `tab:combined` | reduction in total cost against R | `runs/coverage/total_cost_w89.{json,log}`, `runs/coverage/total_cost_paired_proved_circuit.{json,log}` (`scratchpad/total_cost_paired_proved.py`) |
| `tab:mc` | thresholds and one-sided sampling | thresholds: `runs/certify/w6_census_{296_19,424_23,666_29}.json`, `runs/certify/w7_censusfree_766_31.json` (`runs/paper_repro/misc/m2_thresholds.py`); sampling: `runs/paper_repro/mc/summary.json` (1746, 296), `runs/mc_oneside/m2/` (424, 666, 766), `runs/mc_oneside/mc1756_s1{1..4}.json`, `runs/mc_oneside/paired592/` (592); expected accepted counts and pulls: `runs/paper_repro/mc/acceptance_pulls.{py,json}` |
| `tab:corr` | correlated outputs | `runs/paper_repro/corr_bias/` (`corr_w3`, `corr_mc`, `corr_round2`, seed 1) |
| `tab:bias` | bias ratios, effective distance | `runs/paper_repro/corr_bias/bias_table.json`, `w111.json`, `w6_296/bias296.json`; paired-cap rows: `runs/paper_repro/corr_bias/bias_paired.{py,json}` (`latex_rows_conj_single`: U^{-1} inputs made by x -> -x) |
| Sec. weight-8 census | N_8 ≈ 7,900 (range 7,700 to 8,000 over estimators and splits; ±1 form count 6) | `runs/paper_repro/misc/isd8/pool_two_searches.{py,json}` (second set: `runs/stern_p7_w8/`) |

Large histograms use the compiled `dist_weightdist/core_c/dwq_coset` (build with `gcc -O3 -march=native -fopenmp`);
`qmsd/data/performance/hist/` is a cache that `qmsd/protocol.py` refills when empty.
