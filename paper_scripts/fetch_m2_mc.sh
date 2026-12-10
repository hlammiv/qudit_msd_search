#!/bin/bash
# Copy MC checkpoints of the m=2 runs from loranne and lenore into DIR (default ./remote_mc) for fill_m2_results.py.
D=${1:-runs/mc_oneside/m2/remote}; mkdir -p "$D"
scp -q 'loranne:qmsd_mc/out/mc*_s2[12].json.ckpt.json' "$D"/ ; scp -q -P 60022 'lenore_remote:msd_mc_m2/out/mc766_31_s*.json.ckpt.json' "$D"/
ls "$D" | wc -l
