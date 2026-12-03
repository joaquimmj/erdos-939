# Twisted cubics on f^5+g^5+h^5+k^5=0 over F_p: q1 = t(t-1) (roots 0,1,inf), q2..q4 monic cubics,
# saturation only by m1*m3*m4 (degenerate components kept, inspected afterwards). Usage: cubics2.py p
import sys
from sage.all import PolynomialRing, GF, QQ, ideal
p = int(sys.argv[1]); F = QQ if p == 0 else GF(p)
R = PolynomialRing(F, 'a0,a1,a2,b0,b1,b2,c0,c1,c2,m1,m3,m4,z', order='degrevlex')
a0,a1,a2,b0,b1,b2,c0,c1,c2,m1,m3,m4,z = R.gens()
S = PolynomialRing(R, 't'); t = S.gen()
q1 = t*(t-1)
q2 = t**3+a2*t**2+a1*t+a0; q3 = t**3+b2*t**2+b1*t+b0; q4 = t**3+c2*t**2+c1*t+c0
P = m1*q1**5 + q2**5 + m3*q3**5 + m4*q4**5
I = ideal([P[j] for j in range(16)] + [z*m1*m3*m4 - 1])
G = I.groebner_basis()
print('dim', I.dimension(), 'len', len(G), flush=True)
for C in I.minimal_associated_primes():
    print('COMPONENT dim', C.dimension(), list(C.gens())[:20], flush=True)
