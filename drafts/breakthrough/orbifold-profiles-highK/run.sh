#!/bin/bash
# Restart-safe runner: lane L (0 or 1) of 2 processes runs every job part with index % 2 == L whose log has no FINISHED.
# usage: run.sh LANE "name|args|nparts" ...      e.g. run.sh 0 "ico4|2 3 1 4|8"
cd "$(dirname "$0")"; mkdir -p logs
export SCR=/tmp/claude-0/-home-user-erdos-939/d6e7d810-5360-539e-a3a6-82613fab2ccc/scratchpad/ms; mkdir -p $SCR
ulimit -v 3000000
LANE=$1; shift; i=0
for job in "$@"; do
  IFS='|' read -r name args np <<< "$job"
  for ((p=0; p<np; p++)); do
    if (( i++ % 2 != LANE )); then continue; fi
    f=logs/${name}_p${p}of${np}.txt
    grep -q FINISHED "$f" 2>/dev/null && continue
    P=$p/$np TLIM=${TLIM:-60} timeout 1800 nice -n 10 /home/user/sage-venv/bin/python odecide.py $args > "$f.tmp" 2>&1
    mv "$f.tmp" "$f"
  done
done
