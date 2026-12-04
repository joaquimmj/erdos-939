#!/bin/bash
# restart-safe: skips (pattern,chart) already in out_elim.txt
ulimit -v 3000000
for pat in 0000 0001 0011 0012 0014 1234; do
 for c in 0000 0001 0010 0011 0100 0101 0110 0111 1000 1001 1010 1011 1100 1101 1110 1111; do
  grep -q "^$pat $c " out_elim.txt 2>/dev/null && continue
  timeout 900 nice -n 10 /home/user/sage-venv/bin/python elim.py $pat $c >> out_elim.txt 2>&1 || echo "$pat $c TIMEOUT/ERR" >> out_elim.txt
 done
done
echo DONE >> out_elim.txt
