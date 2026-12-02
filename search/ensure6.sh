#!/bin/bash
# Idempotent supervisor of the K = 6 classification (4 parts): kill a worker above 2.5 GB (Singular leaks memory),
# restart every unfinished part that is not running (it resumes from its last PROGRESS line). job6.done when all finished.
# Workers write outside the repo (/home/user/k6out) so the checkout stays clean; the hourly task copies a snapshot into results/kgen and commits it.
cd /home/user/erdos-939/search
[ -e /home/user/job6.done ] && { echo "finished: $(cat /home/user/job6.done)"; exit 0; }
for pid in $(pgrep -f "identities_general.py 5 6"); do
  [ "$(ps -o rss= -p $pid)" -gt 2500000 ] 2>/dev/null && kill $pid
done
sleep 2
n=0
for p in 0 1 2 3; do
  f=/home/user/k6out/K6_part$p.txt
  if grep -q FINISHED $f 2>/dev/null; then n=$((n+1)); continue; fi
  # stuck on one system for over 2 min: kill, log HARD (the restarted worker reports it MODHARD and moves on)
  # (CUR is rewritten per system and touched every 60 s while enumerating; empty but stale = hung elsewhere: just restart)
  if [ -e $f.cur ] && pgrep -f "identities_general.py 5 6 $p 4" >/dev/null && [ $(( $(date +%s) - $(stat -c %Y $f.cur) )) -gt 180 ]; then
    pkill -9 -f "identities_general.py 5 6 $p 4"; [ -s $f.cur ] && echo "HARD $(cat $f.cur)" >> $f; : > $f.cur; sleep 1
  fi
  pgrep -f "identities_general.py 5 6 $p 4" >/dev/null || (MODT=2 MAXRSS=1500000 DONE=$f nohup setsid /home/user/sage-venv/bin/python identities_general.py 5 6 $p 4 >> $f 2>&1 &)
done
[ $n = 4 ] && echo "exit 0" > /home/user/job6.done
grep -h "done:" /home/user/k6out/K6_part*.txt | wc -l
