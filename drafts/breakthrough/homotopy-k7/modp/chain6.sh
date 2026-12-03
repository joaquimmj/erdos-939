#!/bin/bash
# session 4: collision-allowed runs on K7 excess 4 (d <= 11) and K8 excess 2, p = 13
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/modp
ulimit -v 2500000
runall() {  # drv p cfg out
  n=$(wc -l < $3); touch $4
  while [ "$(grep -c '^DONE' $4)" -lt "$n" ]; do
    OUT=$4 timeout 1100 nice -n 19 python3 $1 $2 $3 >> $4
  done; echo "FINISHED $1 $2 $3 $(grep -c '^HIT' $4) HIT lines" >> chainlog6.txt
}
export COLL=1
runall drive3.py 13 K7_ex4_small.txt K7_ex4_small_p13_coll.txt
runall drive3.py 13 K8_ex2.txt K8_ex2_p13_coll.txt
