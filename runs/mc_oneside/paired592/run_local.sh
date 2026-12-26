#!/bin/bash
# One-sided MC for the paired-cap code [[592,94,8]]_7 at eps = 2.2%: three seeds, 7e7 shots each (local).
# Started with:  setsid nohup ./run_local.sh > run_local.out 2>&1 < /dev/null &
# and one guard on its session id (see README.md).  Rerunning resumes each seed from its *.ckpt.json.
D=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MC_BATCH=100000
cd $D/work          # the runner reads runs/certify/mc_mats_592_7.npz relative to the working directory
for s in 1 2 3; do
  (ulimit -v 4000000; nice -n 19 python3 -u $D/mc_sparse_oneside.py 592_7 0.022 7e7 $D/mc592_7_e0220_s$s.json $s > $D/mc592_7_e0220_s$s.log 2>&1) &
done; wait
