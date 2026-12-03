"""Run family F up to Y <= T and report solutions + heuristic expected count per decade of Y (and of e ~ 40 Y^5).
expected = sum over representations n = X^2+Y^2 (n cube-full, enumerated exactly) of density of admissible Y near Y.
usage: python3 runF.py T"""
import sys, time, bisect
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import rpowerful
from famF import search
from math import log10
T = int(float(sys.argv[1]))
M = sorted(m for m in rpowerful(5, T) if m % 2 and m % 5)
adm = sorted(set((m << a) * 5**b for m in M for a in range(4, 64) for b in range(4, 30) if (m << a) * 5**b <= T))
adm0 = sorted(set(m << a for m in M for a in range(4, 64) if (m << a) <= T))   # b = 0 variant used when 25 | n is impossible to know here
def dens(L, y):
    k = 1.5; return (bisect.bisect(L, y*k) - bisect.bisect(L, y/k)) / (y*(k - 1/k))
dec = {}
def w(X, Y):
    v = dens(adm, Y) + (dens(adm0, Y) if (X*X + Y*Y) % 25 == 0 else 0); dec[int(log10(Y))] = dec.get(int(log10(Y)), 0) + v; return 0
t0 = time.time(); sols, cnt = search(T, wfun=w)
print(f'T={T:.3g} n={cnt[0]} reps={cnt[1]} solutions={len(sols)} time={time.time()-t0:.0f}s')
print('expected  per decade of Y:', {k: round(v, 4) for k, v in sorted(dec.items())})
print('total expected', round(sum(dec.values()), 4))
for X, Y in sols: print('SOLUTION', X, Y)
