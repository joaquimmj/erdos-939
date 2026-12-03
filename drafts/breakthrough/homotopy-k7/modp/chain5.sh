#!/bin/bash
# resume t -> -t part 120 mod 23 (chain3 was stopped at its 2 h limit), then chain4
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7
ulimit -v 2500000
f=negp/p120_p23.txt
while ! grep -q FINISHED $f; do
  s=$(grep -E "CHECKPOINT" $f | tail -1 | awk '{print $2}'); s=${s:-0}
  SKIP=$s timeout 1100 nice -n 19 python3 negmodp.py 5 8 23 120 134 $f || [ $? -eq 3 ] || { echo "P120 FAIL" >> modp/chainlog3.txt; break; }
done
echo "P120 $(tail -1 $f)" >> modp/chainlog3.txt
exec modp/chain4.sh
