#!/bin/bash
# t -> -t symmetric K = 8 configurations, exact over Q, one structure per part, restarts at checkpoints (Singular leaks)
cd /home/user/erdos-939/drafts/breakthrough/homotopy-k7
ulimit -v 2500000
mkdir -p neg8
for p in $(seq 0 133); do
  f=neg8/p$p.txt
  while ! grep -q FINISHED $f 2>/dev/null; do
    skip=$(grep CHECKPOINT $f 2>/dev/null | tail -1 | awk '{print $2}'); skip=${skip:-0}
    SKIP=$skip timeout 1100 nice -n 19 /home/user/sage-venv/bin/python negsym.py 5 8 $f 30 $p 134 >> neg8/log.txt 2>&1
    rc=$?
    if [ $rc -ne 3 ] && ! grep -q FINISHED $f; then
      # timeout or crash: checkpoint from last PROGRESS line is not exact; record and move on
      echo "PART $p FAILED rc=$rc skip=$skip" >> neg8/log.txt; echo "FINISHED-INCOMPLETE rc=$rc" >> $f
    fi
  done
done
echo ALLDONE >> neg8/log.txt
