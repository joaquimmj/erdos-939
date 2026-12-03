#!/home/user/sage-venv/bin/python
# Elliptic quartics on F invariant under u0<->u1, u2<->u3:  C: u0u1 = a s^2 + b s t + c t^2, u2u3 = d s^2 + e s t + f t^2
# (s = u0+u1, t = u2+u3).  x^5+y^5 = s^5 - 5 p s^3 + 5 p^2 s  ==>  C on F iff the binary quintic below vanishes.
from sage.all import QQ, PolynomialRing, GF
import sys
QQ = GF(int(sys.argv[1])) if len(sys.argv) > 1 else QQ
R = PolynomialRing(QQ, 'a,b,c,d,e,f,s,t', order='degrevlex'); a,b,c,d,e,f,s,t = R.gens()
p = a*s**2 + b*s*t + c*t**2; q = d*s**2 + e*s*t + f*t**2
Q5 = s**5 - 5*p*s**3 + 5*p**2*s + t**5 - 5*q*t**3 + 5*q**2*t
eqs = [Q5.coefficient({s: 5-k, t: k}) for k in range(6)]
eqs = [R(e_) for e_ in eqs]
I = R.ideal(eqs)
print('dim', I.dimension())
for P in I.minimal_associated_primes(): print(P.gens())
