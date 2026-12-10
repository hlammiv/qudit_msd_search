#!/bin/bash
# Build runkit.tar.gz: the code the three jobs import + the kit + its data (no caches, no outputs).  ~1 MB.
# Recipients: tar xzf runkit.tar.gz && cd prime_msd_runkit && see runkit/README.md
set -e
cd "$(dirname "$0")/.."
OUT=${1:-runkit.tar.gz}
FILES=$(ls primepower_msd/*.py; echo primepower_msd/data/graft_d5_z4.json;
        for f in corr_csum corr_escape corr_fb corr_host corr_window cult_escape_e2e escape_keep_rules; do echo scratchpad/$f.py; done;
        ls runkit/*.py runkit/*.md runkit/*.txt runkit/*.sh runkit/*.xlsx runkit/data/*;
        ls runkit/out/escape/*/manifest.json runkit/out/escape/*/frames.npz 2>/dev/null)   # shared frame sets: every machine must use these
tar czf "$OUT" --transform 's,^,prime_msd_runkit/,' $FILES
echo "wrote $OUT ($(du -h "$OUT" | cut -f1))"
