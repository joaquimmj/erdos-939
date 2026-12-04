"""Inspect the solutions of system_m at a fixed rational t: Groebner over Q, minimal associated primes.
usage: inspect_m.py FAMILY m PATTERN CHART t"""
import sys
from sage.all import QQ, PolynomialRing, ideal
from setup_m import system_m
name, m, pat, chart, t0 = sys.argv[1], int(sys.argv[2]), tuple(int(c) for c in sys.argv[3]), sys.argv[4], QQ(sys.argv[5])
names, eqs = system_m(name, m, pat, chart)
R = PolynomialRing(QQ, [v for v in names if v != 't'], order='lex')
I = ideal([R(str(e.subs(t=t0))) for e in eqs if e.subs(t=t0) != 0])
print('t =', t0, 'dim', I.dimension(), 'vdim', I.vector_space_dimension() if I.dimension() == 0 else None)
for P in I.minimal_associated_primes():
    print('PRIME:', [str(g) for g in P.gens()])
