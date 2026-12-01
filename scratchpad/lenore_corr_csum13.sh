#!/bin/bash
# 2026-11-30 lenore, LOW PRIORITY: D=13 check of the correlated CSUM / two-patch memory fit (corr_csum_fit.py D>=7 predicts
# CSUM 4.1e-4 at 3e-3, 3.0e-3 at 4e-3 per basis); both bases, 3e4 shots each, 8 workers (batches of 3 seeds), nice 19, guard 26/24
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 16000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/corr_csum_chunks.py 8 13 3e-3,4e-3 30000 30000 runs/surface/corr_csum13_tick1.jsonl 1.0
echo "done $(date)"
