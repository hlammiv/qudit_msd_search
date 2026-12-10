#!/bin/bash
# remaining small-code jobs on lenore: 8 slots from a simple job list (xargs -P 8)
cd ~/paper_repro_mc
ulimit -v 2000000; export OMP_NUM_THREADS=1
cat > jobs_small.txt <<'J'
[[44,5,3]]_7 strat 0.05 1e6 202 out/small_44_5_3_7_strat_e0.05.json
[[44,5,3]]_7 direct 0.02 1e8 101 out/small_44_5_3_7_direct_e0.02.json
[[44,5,3]]_7 strat 0.02 1e6 202 out/small_44_5_3_7_strat_e0.02.json
[[18,5,4]]_23 direct 0.2 1e8 101 out/small_18_5_4_23_direct_e0.2.json
[[18,5,4]]_23 strat 0.2 1e6 202 out/small_18_5_4_23_strat_e0.2.json
[[18,5,4]]_23 direct 0.1 1e8 101 out/small_18_5_4_23_direct_e0.1.json
[[18,5,4]]_23 strat 0.1 1e6 202 out/small_18_5_4_23_strat_e0.1.json
[[18,5,4]]_23 direct 0.05 1e8 101 out/small_18_5_4_23_direct_e0.05.json
[[18,5,4]]_23 strat 0.05 1e6 202 out/small_18_5_4_23_strat_e0.05.json
[[18,5,4]]_23 direct 0.02 1e8 101 out/small_18_5_4_23_direct_e0.02.json
[[18,5,4]]_23 strat 0.02 1e6 202 out/small_18_5_4_23_strat_e0.02.json
J
for s in 301 302 303 304 305 306 307 308 309 310; do echo "[[18,5,4]]_23 direct 0.02 2e8 $s out/small_18_5_4_23_direct_e0.02_s$s.json" >> jobs_small.txt; done
xargs -P 8 -L 1 nice -n 19 ~/cap_validate_work/venv/bin/python -u mc_small.py < jobs_small.txt >> out/small.log 2>&1
