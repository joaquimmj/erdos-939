#!/bin/bash
# iota-symmetric K = 7, all excesses, exhaustive mod p (sequential, each run < 20 min, resumable)
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/isym
ulimit -v 2500000
n=$(wc -l < K7_all.txt)
for p in $@; do
  out=K7_all_p$p.txt; touch $out
  while [ "$(grep -c '^DONE' $out)" -lt "$n" ]; do
    OUT=$out timeout 1100 nice -n 19 python3 isymp.py $p K7_all.txt >> $out
  done
  echo "FINISHED p=$p $(grep -c '^HIT' $out) HIT lines $(date)" >> chainlog.txt
done
