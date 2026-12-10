#!/bin/bash
# Local one-sided MC seeds for the m=2 codes; pooled with the loranne (424/666) and lenore (766) seeds.
cd /home/hlamm/Desktop/QC/prime_msd
export OMP_NUM_THREADS=1 MC_BATCH=100000
for a in "766_31 0.024 51 1.6e9" "766_31 0.024 52 1.6e9" "766_31 0.024 53 1.6e9" "766_31 0.024 54 1.6e9" \
         "666_29 0.025 51 1.65e9" "666_29 0.025 52 1.65e9" "424_23 0.04 51 1.75e9" "424_23 0.04 52 1.75e9"; do set -- $a
  (ulimit -v 1000000; nice -n 15 python3 -u scratchpad/mc_sparse_oneside.py $1 $2 $4 runs/mc_oneside/m2/mc$1_s$3.json $3 > runs/mc_oneside/m2/mc$1_s$3.log 2>&1) &
done; wait
