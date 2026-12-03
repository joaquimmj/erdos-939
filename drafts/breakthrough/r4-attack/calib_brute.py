"""Exact count of coprime a + b = c (a <= b, a >= 1), all r-full, c <= X, vs the singular-series heuristic (singular.py)."""
import sys
from math import gcd
sys.path.insert(0, '/home/user/erdos-939/search'); sys.path.insert(0, '.')
from rpow import rpowerful
from singular import expected
for r, X, c0 in ((2, 10**7, 10**3), (3, 10**10, 10**3)):
    L = rpowerful(r, X); S = set(L); cnt = 0; cnt_c0 = 0
    for i, a in enumerate(L):
        for b in L[i:]:
            c = a + b
            if c > X: break
            if c in S and gcd(a, b) == 1:
                cnt += 1; cnt_c0 += c >= c0
    k = len(rpowerful(r, X)) / X**(1 / r)
    print(f'r={r} X={X:.0e}: observed {cnt} ({cnt_c0} with c>={c0}), heuristic c in [{c0},{X:.0e}]: {expected(r, k, c0, X):.1f}')
