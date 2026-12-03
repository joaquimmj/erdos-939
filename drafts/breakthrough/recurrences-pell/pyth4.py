"""r=4 solutions with all three terms perfect squares  <=>  primitive Pythagorean triples with powerful sides:
a^2 + b^2 = c^2, a, b, c powerful (a^2 4-powerful iff a powerful).  a = m^2-n^2, b = 2mn, c = m^2+n^2, m>n>0,
gcd 1, opposite parity: m-n, m+n odd coprime => both powerful; 2mn powerful <=> odd one powerful and odd part of even one powerful.
Exhaustive over m, n <= L.  usage: pyth4.py L"""
import sys, numpy as np
from math import gcd, isqrt
from sympy import factorint
L = int(float(sys.argv[1]))
def powerful(N):   # all powerful numbers <= N (a^2 b^3, b squarefree), sorted
    out = set()
    for b in range(1, int(round(N ** (1/3))) + 2):
        if b**3 > N: break
        if any(b % (p*p) == 0 for p in range(2, isqrt(b)+1)): continue
        for a in range(1, isqrt(N // b**3) + 1): out.add(a*a*b**3)
    return np.array(sorted(out), dtype=np.int64)
P2 = powerful(2*L); P = P2[P2 <= L]
O = P[P % 2 == 1]                                   # odd powerful
E = np.unique(np.concatenate([O[O*2**k <= L] * 2**k for k in range(1, 64) if 2**k <= L]))   # 2^k * odd powerful, k>=1
O2 = P2[P2 % 2 == 1]
print('L', L, '#odd', len(O), '#even', len(E), flush=True)
def isP(arr):
    i = np.searchsorted(O2, arr); i = np.minimum(i, len(O2)-1); return O2[i] == arr
pairs = []
for a in O.tolist():
    s = a + E; d = np.abs(a - E)
    k = isP(s) & isP(d)
    for b in E[k].tolist():
        if gcd(a, b) == 1: pairs.append((max(a, b), min(a, b)))
print('pairs with m, n, m-n, m+n all ok:', len(pairs), flush=True)
def ispow(x): return all(e >= 2 for e in factorint(x).values())
hits = []
for m, n in pairs:
    c = m*m + n*n
    print('partial', m, n, factorint(c), flush=True)
    if ispow(c): hits.append((m, n)); print('HIT', m, n, m*m-n*n, 2*m*n, c, flush=True)
print('done hits', hits)
