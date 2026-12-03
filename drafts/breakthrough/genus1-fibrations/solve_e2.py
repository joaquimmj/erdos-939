from sage.all import *
R = PolynomialRing(QQ, 'r0,r1,r2,l2,l3,l4,w', order='degrevlex'); r0,r1,r2,l2,l3,l4,w = R.gens()
T = PolynomialRing(R, 't'); t = T.gen()
F = (t-1)**3 + l2*t**3*(t-r0)**3 + l3*(t-r1)**6 + l4*(t-r2)**6
s = r0*r1*r2*(r0-1)*(r1-1)*(r2-1)*(r0-r1)*(r0-r2)*(r1-r2)*l2*l3*l4
I = R.ideal(F.list() + [1 - w*s])
print(I.dimension())
for comp in I.minimal_associated_primes():
    print(comp.gens())
