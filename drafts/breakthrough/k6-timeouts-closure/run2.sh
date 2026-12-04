#!/bin/bash
# run msolve pass on the two chunks in parallel (2 processes max), restart-safe
cd /home/user/erdos-939/drafts/breakthrough/k6-timeouts-closure
ulimit -v 3000000
export MST=${MST:-300}
for c in chunk_00 chunk_01; do
  nice -n 10 timeout 1700 /home/user/sage-venv/bin/python ms.py $c MS_${PR:-536870909}_$c.txt ${MODE:-sp} > /dev/null 2>log_$c.txt &
done
wait
