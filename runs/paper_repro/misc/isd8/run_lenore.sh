#!/bin/bash
# 2 sets x 14 searches; set A seeds 1001..1014, set B seeds 2001..2014; 3400 Stern 2+2 iterations each.
cd ~/paper_repro_misc
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=.
for s in $(seq 1001 1014) $(seq 2001 2014); do echo $s; done | \
  xargs -P 6 -I{} nice -n 19 ~/cap_validate_work/venv/bin/python isd_census8.py block1746.npz {} 3400 out/s{}.json >> census.log 2>&1
echo ALLDONE >> census.log
