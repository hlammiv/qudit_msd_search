#!/bin/bash
# 2026-11-26 lenore: closed-window escape, d=4, p=1e-3, priors, 4e6 cultivation shots + 1.5e7 clean frames, seed 400000 (tightens the cut 9-10 floor / zero-event UL)
# 2026-11-28: restarted with 4 workers (was 14, paused on CPU since 11-27 05:29 before any checkpoint); one guard over this + CSUM at 30/28
# 2026-11-28 06:50: CSUM done; restarted with 12 workers and EKR_CORR=1 (base + correlated decoder on the same shots; base ckpts of 20 slices not reusable, new _corr ckpt dir)
#   code verified on lenore (pymatching 2.4.0): ref_corr.py 2x3000 shots identical to local reference
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=.:scratchpad OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 EKR_D=4 EKR_PRIORS=runs/surface/priors_d4_s0.npz EKR_SEED=400000 EKR_CKPT=runs/surface/ckpt_s400000
export EKR_CORR=1 EKR_OUT=runs/surface/ekr_corr_s400000.jsonl EKR_CORR_DUMP=runs/surface/ekr_corr_s400000.npz
ulimit -v 6000000
echo "start $(date)"
nice -n 19 ~/cap_validate_work/venv/bin/python -u scratchpad/escape_keep_rules.py 1e-3 4000000 15000000 12 par-hooks-f1 one+gap-tick1-closed
echo "done $(date)"
