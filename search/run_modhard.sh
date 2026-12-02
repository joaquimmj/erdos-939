#!/bin/bash
# usage run_modhard.sh p : second pass on the MODHARD systems of K6_part$p. decide_modhard.py rewrites out.cur before
# each system; if it stays the same for over 150 s (Singular not interrupted by the 60 s alarm), kill and log STUCK.
i=/home/user/k6out/K6_part$1.txt; o=/home/user/k6out/MH_part$1.txt
until grep -q FINISHED $o.log 2>/dev/null; do
  : > $o.cur; /home/user/sage-venv/bin/python /home/user/erdos-939/search/decide_modhard.py $i $o >> $o.log 2>&1 &
  pid=$!
  while kill -0 $pid 2>/dev/null; do
    sleep 10
    if [ -s $o.cur ] && [ $(( $(date +%s) - $(stat -c %Y $o.cur) )) -gt 150 ]; then
      kill -9 $pid; echo "STUCK $(cat $o.cur)" >> $o; : > $o.cur
    fi
  done
done
