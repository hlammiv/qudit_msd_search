# One-sided Monte Carlo for the paired-cap code [[592,94,8]]_7 (row of the paper's `tab:mc`)

Same runner and noise model as the other rows of the table (`mc_sparse_oneside.py`, an unchanged copy of
`scratchpad/mc_sparse_oneside.py` = `runs/paper_repro/mc/mc_sparse_oneside.py`: uniform Z noise at rate eps on every
input, error count from Binomial(n, eps), positions without replacement, accept iff G0 e = 0, output i wrong iff
(H1 e)_i != 0; checkpoint after every batch in `OUT.json.ckpt.json`, a rerun resumes).

Files
- `build_592.py` -> `work/runs/certify/mc_mats_592_7.npz` (G0 116 x 592 of rank 46, H1 94 x 592, p = 7) and
  `mc_mats_592_7_checks.json`.  Code: charge g = x1(x1-1)(x1-2)(x1-3)(x1-4) on F_7^4, r = 6 (support = the hyperplanes
  x1 = 5, 6; charges +1, -1; raw U states only), outputs S = Y x {5, 6} with the 47-point Y of
  `runs/weighted/grow_Y47_a.json` (identical to the Y of the d'' certificate `runs/weighted/pc_cert_Y47a.json`);
  G0, H1 = `qmsd.weighted.weighted_code(GX, mu, S, 7)`, the same call as the weight-8 census
  (`scratchpad/census_paired_w8.py`).  Checks: n = 592, k = 94, rank G0 = 46 = 140 - 94; the 189 line d'-words lifted as
  (a | -a) and the 289 d''-words of the exact census (`runs/weighted/mitm44/v2_dpp_Y47a.json`) lifted to either
  hyperplane are all weight-8, accepted, and fail outputs; a one-sided weight-4 lift is rejected.  Rerunning the census
  script on this construction reproduces `runs/weighted/pc_census_w8_Y47a_exact.json` (A_8 = 18,012, L_8 = 9,120.9).
- `run_local.sh`: the three seeds (1, 2, 3), eps = 2.2%, 7e7 shots each.
- `mc592_7_e0220_s{1,2,3}.{log,json,json.ckpt.json}`: logs, results, checkpoints.  `guard.log`: pause guard.
- `pool.py` -> `summary.json` (pooled counts, expected accepted count, pull, rule of three).

Command lines (from the repo root, 2026-12-25, local)

    PYTHONPATH=. python3 runs/mc_oneside/paired592/build_592.py
    cd runs/mc_oneside/paired592
    setsid nohup ./run_local.sh > run_local.out 2>&1 < /dev/null &
    # one guard on the session id SID of run_local.sh: pause above 17 cores of other load or below 1.5 GB available
    GUARD_MEM_MIN_GB=1.5 setsid nohup python3 -u ../../../scratchpad/polite_guard_mem.py SID 17 15 30 > guard.log 2>&1 < /dev/null &
    python3 pool.py 0.022 mc592_7_e0220_s?.json.ckpt.json

`run_local.sh` runs, for s = 1, 2, 3, inside `work/`:

    ulimit -v 4000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MC_BATCH=100000 nice -n 19 \
      python3 -u ../mc_sparse_oneside.py 592_7 0.022 7e7 ../mc592_7_e0220_s$s.json $s > ../mc592_7_e0220_s$s.log 2>&1
