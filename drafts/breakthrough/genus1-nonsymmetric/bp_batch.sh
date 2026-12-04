#!/bin/bash
# usage: bp_batch.sh PAT CHART H p1 p2 ...   (two at a time)
pat=$1; ch=$2; H=$3; shift 3
for p in "$@"; do
  grep -q "^$p:" bp_${pat}_${ch}_h${H}.txt 2>/dev/null && continue
  GOLD=1 nice -n 10 /home/user/sage-venv/bin/python bpoly_modp.py $pat $ch $H $p > /dev/null 2>&1 &
  while [ $(jobs -r | wc -l) -ge 2 ]; do sleep 2; done
done
wait
