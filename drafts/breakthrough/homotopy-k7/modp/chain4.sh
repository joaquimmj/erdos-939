#!/bin/bash
# session 4, after chain3's p120 step: collision-allowed F_p runs (modp3, COLL=1), then K7 excess 4 (distinct roots).
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/modp
ulimit -v 2500000
runall() {  # drv p cfg out
  n=$(wc -l < $3); touch $4
  while [ "$(grep -c '^DONE' $4)" -lt "$n" ]; do
    OUT=$4 timeout 1100 nice -n 19 python3 $1 $2 $3 >> $4
  done; echo "FINISHED $1 $2 $3 $(grep -c '^HIT' $4) HIT lines" >> chainlog4.txt
}
export COLL=1
cp ../gcfg_K4_ex1.txt cal_K4.txt; cp ../gcfg_K6_conic_cal.txt cal_conic.txt
runall drive3.py 11 cal_K4.txt cal_K4_p11_coll.txt
runall drive3.py 13 cal_conic.txt cal_conic_p13_coll.txt
runall drive3.py 13 K7_ex23.txt K7_ex23_p13_coll.txt
unset COLL
runall drive.py 13 K7_only4.txt K7_only4_p13.txt
