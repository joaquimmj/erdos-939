#!/home/user/sage-venv/bin/python
# Analyse fibre lam of the genus-6 pencil G1 + lam*G2 on F (residual to the 5 lines): components over K, their Hilbert
# polynomials, singular schemes, geometric genus (Singular normal.lib genus).  Usage: fiber.py lam [p [k]]
import sys
from sage.all import QQ, GF, PolynomialRing, matrix, singular
lamv = QQ(sys.argv[1]); p = int(sys.argv[2]) if len(sys.argv) > 2 else 0; k = int(sys.argv[3]) if len(sys.argv) > 3 else 1
K = QQ if p == 0 else GF(p**k, 'a')
R = PolynomialRing(K, 'u0,u1,u2,u3'); u0,u1,u2,u3 = U = R.gens()
F = sum(u**5 for u in U); G1 = u1*u3**2 + u0**2*u2; G2 = u0*u1**2 + u2**2*u3
S = PolynomialRing(K, 'b,s,t,u0,u1,u2,u3', order='lex'); b,s,t,v0,v1,v2,v3 = S.gens()
Lid = R.ideal([R(str(g)) for g in S.ideal([b**5+1, v0-b*t, v1+b**2*s, v2-s, v3-t]).elimination_ideal([b,s,t]).gens()])
I = R.ideal([F, G1 + K(lamv)*G2]).saturation(Lid)[0]
print('fibre lam =', lamv, 'over', K, ': hilbert', I.hilbert_polynomial())
singular.lib('normal.lib')
for P in I.primary_decomposition():
    Q = P.radical()
    J = matrix(R, [[g.derivative(u) for u in U] for g in Q.gens()])
    Sg = (Q + R.ideal(J.minors(2))).saturation(R.ideal(U))[0]
    g = singular.genus(singular(Q)) if Q.hilbert_polynomial().degree() == 1 else None
    print(' comp: hilbert', P.hilbert_polynomial(), 'reduced', P == Q, 'sing length', Sg.hilbert_polynomial(),
          'sing pts', Sg.radical().hilbert_polynomial(), 'geom genus', g, '| low-deg gens', [h for h in Q.gens() if h.degree() <= 3])
