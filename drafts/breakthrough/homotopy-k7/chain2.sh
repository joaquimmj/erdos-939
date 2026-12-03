#!/bin/bash
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7
ulimit -v 2500000
while pgrep -f "chain.sh" > /dev/null; do sleep 20; done
timeout 1150 nice -n 19 python3 symenum.py 5 8 1 cfg_K8_ex1.txt > log_symenum_K8.txt 2>&1
ITERS=150 SIG=1.0 timeout 1150 nice -n 19 python3 run.py cfg_K8_ex1.txt out_K8_ex1.txt 200 > log_K8_ex1.txt 2>&1
timeout 1150 nice -n 19 python3 symenum.py 5 7 3 cfg_K7_ex3.txt > log_symenum_K7_3.txt 2>&1
grep "^(3," cfg_K7_ex3.txt > cfg_K7_only3.txt
for k in 0 1 2; do
  ITERS=150 SIG=1.0 timeout 1150 nice -n 19 python3 run.py cfg_K7_only3.txt out_K7_ex3_$k.txt 200 $k 3 > log_K7_ex3_$k.txt 2>&1
done
