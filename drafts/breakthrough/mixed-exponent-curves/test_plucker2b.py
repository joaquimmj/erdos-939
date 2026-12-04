"""Falsification test 2: every genuine minimal coprime 4-term relation found by search/identities.py at LOW thresholds
(emin = 2, 3; these have many high-order coincidences at 0, infinity and shared roots) must pass plucker2.ok."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/erdos-939/search'); sys.argv = ['x']
import identities as I
from plucker2 import ok
tot = bad = 0
for emin in (2, 3):
    for d in range(4, 9 if emin == 2 else 10):
        for R in ([Fr(1), Fr(-1)], [Fr(1), Fr(-1), Fr(2)], [Fr(1), Fr(2), Fr(1, 2)], [Fr(1), Fr(-1), Fr(2), Fr(-2)]):
            if len(R) == 4 and d > 6: continue
            rel, n = I.relations(d, R, emin)
            for labels, co in rel:
                st = tuple(tuple(j for j, e in enumerate(es) if e) for a, es in labels)
                pat = tuple((a, tuple(e for e in es if e)) for a, es in labels)
                tot += 1
                if not ok(st, pat, d): bad += 1; print('VIOLATION', d, R, labels)
print('relations tested', tot, 'violations', bad)
