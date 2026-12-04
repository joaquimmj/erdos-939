"""Falsification test of Theorem B (obstruction-theorem/plucker.py, rmin) asked for by completeness-critic D.3(a):
every genuine minimal coprime 4-term relation found by search/identities.py at thresholds emin = 2, 3 (high-order
coincidences at 0, infinity and shared roots) must have excess >= 0.  Also reports how many are tight (excess 0)."""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/erdos-939/search'); sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/obstruction-theorem')
sys.argv = ['x']
import identities as I
from plucker import excess
tot = bad = tight = 0
for emin in (2, 3):
    for d in range(4, 9 if emin == 2 else 10):
        for R in ([Fr(1), Fr(-1)], [Fr(1), Fr(-1), Fr(2)], [Fr(1), Fr(2), Fr(1, 2)], [Fr(1), Fr(-1), Fr(2), Fr(-2)],
                  [Fr(1), Fr(-1), Fr(1, 2), Fr(-2)], [Fr(1), Fr(3), Fr(-1), Fr(-3)]):
            if len(R) == 4 and d > 6: continue
            rel, n = I.relations(d, R, emin)
            for labels, co in rel:
                st = tuple(tuple(j for j, e in enumerate(es) if e) for a, es in labels)
                pat = tuple((a, tuple(e for e in es if e)) for a, es in labels)
                ex = excess(st, pat, d); tot += 1
                if ex is None or ex < 0: bad += 1; print('VIOLATION', d, R, labels, ex)
                elif ex == 0: tight += 1
print('relations tested', tot, 'violations', bad, 'tight (excess 0)', tight)
