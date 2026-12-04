#!/bin/bash
# usage: run_ms.sh infile outprefix   -- two workers, each stopped after 25 min (restart-safe: rerun to continue)
cd /home/user/erdos-939/drafts/breakthrough/mixed-exponent-curves
ulimit -v 3000000
for k in 0 1; do timeout 1500 nice -n 10 python3 ms.py $1 $2_$k.txt $k 2 45 & done; wait
