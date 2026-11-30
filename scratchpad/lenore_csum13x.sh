#!/bin/bash
# 2026-11-30 lenore, LOW PRIORITY: rerun the two D=13 seq X points that hit MemoryError under ulimit 8 GB (2e-3 1e5, 3e-3 5e4);
# CSUM_BASES=X (same seeds as before), ulimit 12 GB, 2 workers, nice 19, guard 18/15
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CSUM_BASES=X
ulimit -v 12000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u -m primepower_msd.logical_csum sweep 4 2 13 2e-3,3e-3 100000 50000 seq tick1
echo "done $(date)"
