#!/bin/bash
# local launcher (max 4 concurrent slots); each slot runs its jobs sequentially
D=/home/hlamm/Desktop/QC/prime_msd/runs/paper_repro/mc
export OMP_NUM_THREADS=1 PYTHONPATH=/home/hlamm/Desktop/QC/prime_msd
ulimit -v 2000000
S="nice -n 19 python -u $D/mc_sparse_oneside.py"
cd $D/work
( $S 1746 0.007 1e8 $D/out/m1746_e0070_s1.json 1 > $D/out/m1746_e0070_s1.log 2>&1 ) &
( for s in 2 3; do $S 1746 0.007 3e7 $D/out/m1746_e0070_s$s.json $s > $D/out/m1746_e0070_s$s.log 2>&1; done ) &
( $S 1746 0.007 3e7 $D/out/m1746_e0070_s4.json 4 > $D/out/m1746_e0070_s4.log 2>&1
  for s in 1 2 3 4; do $S 296_19 0.0375 1e7 $D/out/m296_e0375_s$s.json $s > $D/out/m296_e0375_s$s.log 2>&1; done ) &
( cd $D; for c in '[[8,1,2]]_3' '[[44,5,3]]_7' '[[18,5,4]]_23'; do t=$(echo "$c" | tr -d '[]' | tr ',' '_');
    for e in 0.2 0.1 0.05 0.02; do
      nice -n 19 python -u mc_small.py "$c" direct $e 1e8 101 out/small_${t}_direct_e$e.json >> out/small.log 2>&1
      nice -n 19 python -u mc_small.py "$c" strat $e 1e6 202 out/small_${t}_strat_e$e.json >> out/small.log 2>&1
    done; done
  for s in 301 302 303 304 305 306 307 308 309 310; do nice -n 19 python -u mc_small.py '[[18,5,4]]_23' direct 0.02 2e8 $s out/small_18_5_4_23_direct_e0.02_s$s.json >> out/small.log 2>&1; done ) &
wait
