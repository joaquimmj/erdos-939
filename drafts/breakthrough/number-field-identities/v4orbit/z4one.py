"""Exact (over Q) look at one Z4 system: grp ((5,2),(6,2)), k = 3."""
from sage.all import QQ, PolynomialRing
S = PolynomialRing(QQ, 'c0,c1,c2,c3,u'); c0, c1, c2, c3, u = S.gens()
T = PolynomialRing(S, 't'); t = T.gen()
P5 = t**2 + c1*t + c0; P6 = t**2 + c3*t + c2
G = P5**5 * P6**6; L = G.degree()
eqs = [G[i] for i in range(L + 1) if i % 4 == 3]
J = S.ideal(eqs + [c0 - 1, u*c0*c2 - 1]).elimination_ideal([u])
for Q in J.minimal_associated_primes():
    print(Q.gens())
