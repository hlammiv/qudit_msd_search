#!/bin/bash
# 2026-11-28 lenore: tick-idle (f=1) logical CSUM (seq) + two-patch memory (base) at D=13, to test the D=5-11 fit's
# extrapolation to D=23 (the 10^-10 headline). p=1.5e-3 at 3e5 shots (~6e-5 expected), 2e-3 at 1e5, 3e-3 at 5e4; 4 workers
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 8000000
echo "start $(date)"
for dec in seq base; do
  nice -n 19 ~/cap_validate_work/venv/bin/python -u -m primepower_msd.logical_csum sweep 4 4 13 1.5e-3 300000 300000 $dec tick1
  nice -n 19 ~/cap_validate_work/venv/bin/python -u -m primepower_msd.logical_csum sweep 4 4 13 2e-3,3e-3 100000 50000 $dec tick1
done
echo "done $(date)"
