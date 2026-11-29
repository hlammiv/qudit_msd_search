#!/bin/bash
# 2026-11-28 18:50: replaces the tail of lenore_csum13.sh (its bash killed; its first sweep, seq 1.5e-3 = only 2 tasks, PID 2235462,
# keeps running).  Fills the 2 idle slots now: base 1.5e-3 then base 2e-3,3e-3 (2 workers); seq 2e-3,3e-3 (2 workers) after 2235462 exits.
cd ~/cap_validate_work/prime_msd
export PYTHONPATH=. OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ulimit -v 8000000
PY=~/cap_validate_work/venv/bin/python
echo "start $(date)"
( nice -n 19 $PY -u -m primepower_msd.logical_csum sweep 4 2 13 1.5e-3 300000 300000 base tick1
  nice -n 19 $PY -u -m primepower_msd.logical_csum sweep 4 2 13 2e-3,3e-3 100000 50000 base tick1 ) &
( while kill -0 2235462 2>/dev/null; do sleep 60; done
  nice -n 19 $PY -u -m primepower_msd.logical_csum sweep 4 2 13 2e-3,3e-3 100000 50000 seq tick1 ) &
wait
echo "done $(date)"
