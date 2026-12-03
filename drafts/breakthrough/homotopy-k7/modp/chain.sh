#!/bin/bash
# sequential F_p runs (one process at a time, each < 20 min, resumable), then the leftover t -> -t K = 8 parts
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7/modp
ulimit -v 2500000
runall() {  # p cfg out ntotal
  while [ "$(grep -c '^DONE' $3 2>/dev/null)" -lt "$4" ]; do
    OUT=$3 timeout 1100 nice -n 19 python3 drive.py $1 $2 >> $3
  done; echo "FINISHED $1 $2" >> chainlog.txt
}
runall 19 K7_ex23.txt K7_ex23_p19.txt 1382
cd ..
for spec in "75 0" "119 14002" "120 0" "131 0"; do
  set -- $spec; p=$1; f=neg8/p${p}b.txt; skip=$2
  while ! grep -q FINISHED $f 2>/dev/null; do
    s=$(grep CHECKPOINT $f 2>/dev/null | tail -1 | awk '{print $2}'); s=${s:-$skip}
    SKIP=$s timeout 1100 nice -n 19 /home/user/sage-venv/bin/python negsym.py 5 8 $f 30 $p 134 >> neg8/log_b.txt 2>&1
    rc=$?
    if [ $rc -ne 3 ] && ! grep -q FINISHED $f; then echo "PART $p FAILED rc=$rc skip=$s" >> neg8/log_b.txt; echo "FINISHED-INCOMPLETE rc=$rc" >> $f; fi
  done
done
echo NEG8DONE >> modp/chainlog.txt
cd modp
cp ../gcfg_K7_ex4.txt K7_ex4.txt
runall 13 K7_ex4.txt K7_ex4_p13.txt 30441
grep "^(2," ../gcfg_K8_ex3.txt > K8_ex2.txt
runall 17 K8_ex2.txt K8_ex2_p17.txt 110
