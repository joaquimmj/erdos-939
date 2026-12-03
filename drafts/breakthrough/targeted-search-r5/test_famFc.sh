#!/bin/sh
# famFc.c vs famF.py (itself tested against brute force): identical set of reps (X,Y) with 16 | Y, for T = 1e5, 1e6;
# and identical total rep count at T = 1e12 (python: 42889213).  Admissibility predicate: see test_adm.c (13530 random cases vs sympy).
set -e; D=$(dirname "$0"); S=${TMPDIR:-/tmp}
gcc -O2 -o $S/famFc $D/famFc.c -lm
for T in 100000 1000000; do
  (cd $D && python3 -c "
from famF import search
reps=[]; search($T, allreps=reps)
for X,Y in sorted(set((X,Y) for X,Y in reps if Y%16==0)): print('R',X,Y)") | sort -k2n -k3n > $S/py_$T.txt
  TEST=1 $S/famFc $T SLD 2>/dev/null | grep '^R' | sort -u -k2n -k3n > $S/c_$T.txt
  cmp $S/py_$T.txt $S/c_$T.txt && echo "ok T=$T ($(wc -l < $S/c_$T.txt) reps)"
done
$S/famFc 1e12 SL 2>/dev/null | grep -q 'reps=42889213 ' && echo "ok T=1e12 rep count"
