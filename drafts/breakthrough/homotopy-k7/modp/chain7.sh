#!/bin/bash
# session 5: K8 excess 3 general configs, distinct roots, p = 13 (13 = 1 mod 12: the tetrahedral identity must show up)
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/modp
ulimit -v 2500000
cp -n ../gcfg_K8_ex3.txt K8_ex3.txt
n=$(wc -l < K8_ex3.txt); out=K8_ex3_p13.txt; touch $out
while [ "$(grep -c '^DONE' $out)" -lt "$n" ]; do OUT=$out timeout 1100 nice -n 19 python3 drive3.py 13 K8_ex3.txt >> $out; done
echo "FINISHED K8_ex3 p13 $(grep -c '^HIT' $out) HIT lines $(date)" >> chainlog7.txt
