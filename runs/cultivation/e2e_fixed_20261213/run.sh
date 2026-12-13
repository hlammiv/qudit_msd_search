#!/bin/bash
# Fig. 2 cultivation e2e points with the fixed FrameSim sampler (paper RF-E1), same configs and shot counts as the old file.
cd /home/hlamm/Desktop/QC/prime_msd
ulimit -v 4500000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=.
export CULT_E2E_OUT=runs/cultivation/e2e_fixed_20261213/cult_escape_e2e_fixed.jsonl
J=10
for args in "1e-3 4000000 par-hooks" "7e-4 10000000 par-hooks" "5e-4 20000000 par-hooks" \
            "1e-3 16000000 par-hooks-f1-esc" "7e-4 10000000 par-hooks-f1-esc" "5e-4 20000000 par-hooks-f1-esc"; do
  set -- $args
  echo "$(date +%T) start p=$1 shots=$2 $3"
  timeout 14400 python3 scratchpad/cult_escape_e2e.py $1 $2 $J $3 > /dev/null || echo "$(date +%T) FAILED p=$1 $3"
  echo "$(date +%T) done p=$1 $3"
done
echo ALLDONE
