#!/bin/sh
# batch of root sets for idcost.py (Cmax 2.2); output idcost_batch.txt
ulimit -v 3000000
Q="1,0,1 1,1,1 1,-1,1 -2,0,1 2,0,1 -3,0,1 3,0,1 -1,-1,1 -5,0,1 1,2,2 -1,0,2"
L="-1 2 -2 1/2 -1/2 3 -3 1/3 -1/3 3/2 -3/2 2/3 -2/3 4 -4 5 -5 1/4"
for d in 5 6 7 8 9 10; do
  for u in $L; do nice -n 19 python3 idcost.py $d 2.2 1 $u; done
  for q in $Q; do nice -n 19 python3 idcost.py $d 2.2 $q; nice -n 19 python3 idcost.py $d 2.2 1 $q; nice -n 19 python3 idcost.py $d 2.2 1 -1 $q; nice -n 19 python3 idcost.py $d 2.2 1 2 $q; done
  for u in 2 -2 1/2 -1/2 3 -3 1/3 -1/3 3/2 -3/2 4 -4; do nice -n 19 python3 idcost.py $d 2.2 1 -1 $u; done
  for u in 3 4 1/2 -1/2 -3 3/2 -2 1/3; do nice -n 19 python3 idcost.py $d 2.2 1 2 $u; done
done
echo BATCH_DONE
