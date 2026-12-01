#!/bin/bash
# 2026-11-30 lenore, LOW PRIORITY: closed-window escape at p=5e-4 with the correlated X<->Z decoder (EKR_CORR=1, base on the same shots),
# d=4, 5e-4 residual-frame priors, 2e6 cultivation shots + 1e7 clean frames, seed 500000; 16 workers (12-01 09:55 restart from 10; 60 slices checkpointed), nice 19, guard 30/28
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 EKR_D=4 EKR_PRIORS=runs/surface/priors_d4_p5e-4_s0.npz EKR_SEED=500000 EKR_CKPT=runs/surface/ckpt_5e4_s500000_corr
export EKR_CORR=1 EKR_OUT=runs/surface/ekr_corr_5e4_s500000.jsonl EKR_CORR_DUMP=runs/surface/ekr_corr_5e4_s500000.npz
ulimit -v 6000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/escape_keep_rules.py 5e-4 2000000 10000000 16 par-hooks-f1 one+gap-tick1-closed
echo "done $(date)"
