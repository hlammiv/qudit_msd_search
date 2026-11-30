#!/bin/bash
# 2026-11-30 lenore, LOW PRIORITY: correlated vs Pauli-frame (seq) decoding of the tick-idle logical CSUM and two-patch memory,
# D=5..11, p=1.5e-3,2e-3,3e-3, both bases, 6e4 / 2e4 shots (corr_csum_sweep.py; same shots); 16 workers (chunk-level restart, corr_csum_chunks.py), nice 19, guard 26/24
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 10000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/corr_csum_chunks.py 16 5,7,9,11 1.5e-3,2e-3,3e-3 60000 20000 runs/surface/corr_csum_tick1.jsonl 1.0
echo "done $(date)"
