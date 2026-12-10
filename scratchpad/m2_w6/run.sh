#!/bin/bash
# Exact weight-6 census of [[666,175,6]]_29 (871 buckets) then [[424,105,6]]_23 (553 buckets); 5 workers, resumable.
cd "$(dirname "$0")"
ulimit -v 2500000
run() { M=$1; NB=$2; T=$3; W=5; for i in $(seq 0 $((W-1))); do b0=$((NB*i/W)); b1=$((NB*(i+1)/W)); nice -n 15 ./w6_bucket $M $b0 $b1 4 logs/${T}_run_$i.log & done; wait; }
run p29_k175_G0.txt 871 p29
run p23_k105_G0.txt 553 p23
echo ALLDONE > logs/ALLDONE
