#!/bin/bash
# usage run_modhard.sh p : repasse les MODHARD de K6_part$p ; relance si le process est tué (système bloqué -> STUCK)
i=/home/user/k6out/K6_part$1.txt; o=/home/user/k6out/MH_part$1.txt
until grep -q FINISHED $o.log 2>/dev/null; do
  timeout 900 /home/user/sage-venv/bin/python /home/user/erdos-939/search/decide_modhard.py $i $o >> $o.log 2>&1
  [ -s $o.cur ] && { echo "STUCK $(cat $o.cur)" >> $o; : > $o.cur; }
done
