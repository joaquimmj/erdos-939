# Rational cubic curves on diagonal quintic surfaces over C:
#   mu1 q1^5 + q2^5 + mu3 q3^5 + mu4 q4^5 = 0, q_i binary cubics, pairwise coprime (see NOTES.md).
# Normalisation: roots of q1 -> 0,1,inf : q1 = t(t-1) [case A, squarefree] or t^2(t-1)... handled by CASE.
# q2,q3,q4 monic cubics (no root at inf). Usage: cubics.py p CASE   (CASE A: q1=t(t-1), B: q1 = t^2 (root inf simple) )
import sys
from sage.all import PolynomialRing, GF, QQ, ideal
p = int(sys.argv[1]); case = sys.argv[2]
F = QQ if p == 0 else GF(p)
names = 'a0,a1,a2,b0,b1,b2,c0,c1,c2,m1,m3,m4,z'
R = PolynomialRing(F, names, order='degrevlex')
a0,a1,a2,b0,b1,b2,c0,c1,c2,m1,m3,m4,z = R.gens()
S = PolynomialRing(R, 't'); t = S.gen()
q1 = t*(t-1) if case == 'A' else t**2
q2 = t**3+a2*t**2+a1*t+a0; q3 = t**3+b2*t**2+b1*t+b0; q4 = t**3+c2*t**2+c1*t+c0
P = m1*q1**5 + q2**5 + m3*q3**5 + m4*q4**5
eqs = [P[j] for j in range(16)]
nz = m1*m3*m4*q1.resultant(q2)*q1.resultant(q3)*q1.resultant(q4)*q2.resultant(q3)*q2.resultant(q4)*q3.resultant(q4)
I = ideal(eqs + [z*nz - 1])
G = I.groebner_basis()
print('p =', p, 'case', case, ' dim =', I.dimension(), ' len GB =', len(G))
print(list(G)[:12])
