#!/bin/bash
# 2026-11-30 lenore, LOW PRIORITY: correlated vs plain decoding of the single-patch Z4 host memory, tick f=1, D=5..11,
# p=1.5e-3,2e-3,3e-3,4e-3, both bases, 1e5 / 4e4 shots (corr_host_sweep.py; same shots for both decoders); 6 workers, nice 19, guard 18/15
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 8000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/corr_host_sweep.py 6 5,7,9,11 1.5e-3,2e-3,3e-3,4e-3 100000 40000 runs/surface/corr_host_tick1.jsonl 1.0
echo "done $(date)"
