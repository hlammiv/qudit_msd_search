#!/bin/bash
# Windowed (causal) correlated-decoder check on lenore, 6 workers (2026-12-01); MEAS_DISTILL §5k item 3.
cd ~/cap_validate_work/prime_msd
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=.:scratchpad
exec nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/corr_window.py 6 runs/surface/corr_window.jsonl
