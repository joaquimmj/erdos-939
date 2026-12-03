#!/bin/bash
# session 4: sequential F_p runs (one process at a time, each < 20 min, resumable).
# fixes chain.sh's runall: a missing output file made the DONE count empty and the loop exit at once (false FINISHED).
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/modp
ulimit -v 2500000
runall() {  # p cfg out
  n=$(wc -l < $2); touch $3
  while [ "$(grep -c '^DONE' $3)" -lt "$n" ]; do
    OUT=$3 timeout 1100 nice -n 19 python3 drive.py $1 $2 >> $3
  done; echo "FINISHED $1 $2 $(grep -c '^HIT' $3) HIT lines" >> chainlog3.txt
}
runall 13 K7_ex23.txt K7_ex23_p13.txt
runall 13 K7_ex4_small.txt K7_ex4_small_p13.txt
runall 13 K8_ex2.txt K8_ex2_p13.txt
cd ..
f=negp/p120_p23.txt
while ! grep -q FINISHED $f; do
  s=$(grep CHECKPOINT $f | tail -1 | awk '{print $2}'); s=${s:-0}
  SKIP=$s timeout 1100 nice -n 19 python3 negmodp.py 5 8 23 120 134 $f || [ $? -eq 3 ] || { echo "P120 FAIL" >> modp/chainlog3.txt; break; }
done
echo "P120 $(tail -1 $f)" >> modp/chainlog3.txt
cd modp
runall 13 K7_only4.txt K7_only4_p13.txt
