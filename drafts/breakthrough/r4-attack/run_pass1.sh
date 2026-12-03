#!/bin/bash
# pass 1: fast sieve on all 636 open triples, sequential chunks (one process at a time, each < 25 min)
cd /home/user/erdos-939/drafts/breakthrough/r4-attack; ulimit -v 3000000
for s in $(seq 0 80 640); do
  LIM=3e5 NPRIMES=60 timeout 1480 nice -n 19 /home/user/sage-venv/bin/python mwsieve.py f4_K100.jsonl ms_pass1.jsonl $s $((s+80)) 2>&1 | grep -v "PARI stack" >> ms_pass1.log
  echo "chunk $s exit ${PIPESTATUS[0]}" >> ms_pass1.log
done
echo ALLDONE >> ms_pass1.log
