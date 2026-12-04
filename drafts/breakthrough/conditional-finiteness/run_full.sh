#!/bin/bash
# Restart-safe driver: full independent re-check of max(a,b) <= 1e22 (r = 4), chunks of 100k summand indices.
# usage: run_full.sh PARITY(0|1)   ; chunk k is done by the driver with k%2 == PARITY ; skips finished chunks.
cd "$(dirname "$0")"
F=/tmp/claude-0/r4_1e22.bin
[ -f $F ] || ./r4check gen 1e22 $F > /dev/null
ulimit -v 3000000
for k in $(seq 0 26); do
  [ $((k % 2)) -eq $1 ] || continue
  out=full1e22/chunk_$k.txt
  grep -q "^range" $out 2>/dev/null && continue
  SKIP=1 nice -n 10 ./r4check run 1e22 $F $((k*100000)) $(((k+1)*100000)) > $out.tmp && mv $out.tmp $out
done
