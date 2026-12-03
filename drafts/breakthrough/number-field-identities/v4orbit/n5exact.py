"""Exact over Q: V4 system grp ((5,5),), b = 1, chi = (-1,-1), d = 26 (the n = 5 GENUINE component mod p)."""
from sage.all import QQ, PolynomialRing
import sys
sys.path.insert(0, '.')
from v4scan import system
S, eqs, consts, d = system(QQ, ((5, 5),), 1, -1, -1)
print('d', d, 'neq', len(eqs), flush=True)
u = S.gens()[-1]; sat = u
for c in consts: sat *= c
J = S.ideal(eqs + [sat - 1]).elimination_ideal([u])
print('elim done', flush=True)
for Q in J.minimal_associated_primes():
    print('PRIME', Q.gens(), flush=True)
