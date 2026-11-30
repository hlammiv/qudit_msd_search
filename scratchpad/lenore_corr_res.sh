#!/bin/bash
# 2026-11-29 lenore, LOW PRIORITY: correlated decoder over the residual frames of seeds 200000 and 300000 (d=4 + priors,
# closed window, 4e6 cultivation shots each) with a token 5e4 clean frames (denominator only; the clean rate comes from
# seed 400000's 1.5e7).  Pools 3 seeds' residual frames for the correlated cut-9..12 UL.  6 workers, nice 19, guard 16/12.
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 EKR_D=4 EKR_PRIORS=runs/surface/priors_d4_s0.npz EKR_SLICE=10000 EKR_CORR=1
ulimit -v 6000000
echo "start $(date)"
for s in 200000 300000; do
  EKR_SEED=$s EKR_CKPT=runs/surface/ckpt_corrres_s$s EKR_OUT=runs/surface/ekr_corr_res.jsonl EKR_CORR_DUMP=runs/surface/ekr_corr_res_s$s.npz \
    nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/escape_keep_rules.py 1e-3 4000000 50000 6 par-hooks-f1 one+gap-tick1-closed
done
echo "done $(date)"
