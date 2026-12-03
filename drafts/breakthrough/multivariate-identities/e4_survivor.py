# Exact analysis of the E4 survivor: lam1 (t-r0)^6 + lam2 (t-r1)^6 + lam3 (t+1)^3 + lam4 t^3 (t-sg)^3 = 0
from sage.all import QQ, PolynomialRing, ideal
P = PolynomialRing(QQ, 'r0,r1,sg,l2,l3,l4,w', order='lex'); r0, r1, sg, l2, l3, l4, w = P.gens()
Pt = PolynomialRing(P, 't'); t = Pt.gen()
F = (t - r0)**6 + l2*(t - r1)**6 + l3*(t + 1)**3 + l4*t**3*(t - sg)**3
sat = l2*l3*l4*r0*(r0+1)*r1*(r1+1)*(r0-r1)*sg*(sg+1)*(r0-sg)*(r1-sg)
I = ideal([c for c in F.list()] + [1 - w*sat])
for Q in I.minimal_associated_primes():
    print('PRIME:', Q.gens())
