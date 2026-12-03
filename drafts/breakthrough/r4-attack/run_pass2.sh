#!/bin/bash
# pass 2: stronger sieve (LIM 1.5e6, 200 good primes) on the triples pass 1 left unresolved; chunks of 25, one process at a time
cd /home/user/erdos-939/drafts/breakthrough/r4-attack; ulimit -v 3000000
python3 -c "
import json
R = [json.loads(l) for l in open('ms_pass1.jsonl')]
R = sorted((j for j in R if j['status'] == 'unresolved' and not (j['A'] == 1 and j['C'] == 1)), key=lambda j: (max(j['A'], j['B'], j['C']), j['A'], j['B'], j['C']))
for j in R: print(json.dumps(dict(A=j['A'], B=j['B'], C=j['C'], status='open')))
" > pass2_in.jsonl
n=$(wc -l < pass2_in.jsonl)
for s in $(seq 0 25 $n); do
  LIM=1.5e6 NPRIMES=200 timeout 1480 nice -n 19 /home/user/sage-venv/bin/python mwsieve.py pass2_in.jsonl ms_pass2.jsonl $s $((s+25)) 2>&1 | grep -v "PARI stack" >> ms_pass2.log
  echo "chunk $s exit ${PIPESTATUS[0]}" >> ms_pass2.log
  [ -e STOP2 ] && break
done
echo ALLDONE >> ms_pass2.log
