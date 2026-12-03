#!/bin/bash
# sequential numerical runs (one process at a time, each < 20 min)
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7
ulimit -v 2500000
ITERS=250 SIG=0.5 timeout 1150 nice -n 19 python3 run.py gcfg_K7_ex2.txt out_gK7_ex2.txt 4000 > log_gK7_ex2.txt 2>&1
for k in 0 1 2 3 4 5; do
  ITERS=250 SIG=0.5 timeout 1150 nice -n 19 python3 run.py gcfg_K7_only3.txt out_gK7_ex3_$k.txt 500 $k 6 > log_gK7_ex3_$k.txt 2>&1
done
