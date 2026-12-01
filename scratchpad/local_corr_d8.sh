#!/bin/bash
# 2026-12-01 local, LOW PRIORITY: d=8 spot check of the correlated decoder (corr_d8_check.py), 5 workers, nice 19, ulimit 2 GB each
cd /home/hlamm/Desktop/QC/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 2000000
echo "start $(date)"
nice -n 19 python3 -u scratchpad/corr_d8_check.py 5 8 runs/surface/corr_d8_check.jsonl
echo "done $(date)"
