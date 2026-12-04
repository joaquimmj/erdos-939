"""Exact (over Q) elimination of b for one (pattern, chart):  prints the factorisation of the generator of I cap Q[b].
usage: elim.py PATTERN CHART"""
import sys, time
from sage.all import QQ, PolynomialRing, ideal
from gen import system
pat, chart = sys.argv[1], sys.argv[2]
r = system(pat, chart)
if r is None: print(pat, chart, 'skip'); sys.exit()
names, eqs = r
R = PolynomialRing(QQ, names, order='degrevlex')
I = ideal([R(str(e)) for e in eqs])
t = time.time()
J = I.elimination_ideal([R(v) for v in names if v != 'b'])
g = J.gens()
print(pat, chart, 'time %.1f' % (time.time() - t), 'gens', len(g))
for p in g:
    if p == 0: print('  ZERO (b free)'); continue
    print('  factors:', [(str(f), e) for f, e in p.factor()])
