# Reproduction of the paper's Monte Carlo numbers (Sec. "Monte Carlo validation")

Results: `summary.json` (produced by `summarize.py` from `out/`).

- `small_codes.py` -- code definitions (identical to docs/aanha_mc_guide/make_figures.py) and exact P_acc,
  eps_out two ways: the repo engine (qmsd.performance.profile_exact) and an independent exact character sum
  over weight enumerators -> `small_exact.json` (they agree to ~1e-15 relative). Matrices in `small_mats.npz`.
- `mc_small.py` -- own sampler (direct i.i.d. shots with an honest ratio-estimator error; and a weight-stratified
  estimator with exact Binomial weights). 1e8 shots per point (2.1e9 pooled for [[18,5,4]]_23 at eps=0.02).
- `guide_seed_check.py` -- re-runs the guide's own 4e5-shot call (qmsd.mc_distill.simulate, seed=1) for
  [[18,5,4]]_23 plus 200 other seeds -> `out/guide_seed_check.json`.
- `mc_sparse_oneside.py`, `mc_m2_mats.py` -- copies of the scratchpad scripts (unchanged). `work/runs/certify/`
  holds the matrices they read: mc_mats_1746.npz (copy; sweep draw seed 407) and mc_mats_296_19.npz (built by
  mc_m2_mats.py from the first record of runs/m2_line_sweep/p19_k65.jsonl = seed 0 = the bundle's [[296,65,6]]_19).
- `build_1746s19.py` -> `mc_mats_1746s19.npz` + `mc_mats_1746s19_checks.json`: the paper's [[1746,270,7]]_7 is
  sweep draw seed 19 (runs/certify/p7_k270_seed19.json), same recipe as the seed-407 npz (verified to reproduce it).
- Large-code runs were on lenore (~/paper_repro_mc), seeds 1..8; logs/checkpoints/results copied to `out/`.
  `run_local.sh` and `run_lenore_small.sh` are the launchers (the 1746 local runs were moved to lenore mid-run
  by resuming their checkpoints there).

- `acceptance_pulls.py` -> `acceptance_pulls.json`: accepted count against shots * (1-eps)^n for the seven one-sided
  runs of `tab:mc` and the text after it (per-seed counts read from `out/`, `runs/mc_oneside/` and
  `runs/mc_oneside/m2/`), pulls, total chi-square and p-value, and the same per seed.
