# Conics on diagonal quintic surfaces over C:  mu1 q1^5 + mu2 q2^5 + mu3 q3^5 + mu4 q4^5 = 0, q_i quadratics in t.
# Normalisation (PGL2 + scalings): q1 = t, q2 = t^2+a t+1, q3 = t^2+b t+c, q4 = t^2+d t+e, mu2 = 1.
# (pairwise coprime + squarefree forced, see NOTES.md). Usage: conics.py [p]  (p=0 -> over Q)
import sys
from sage.all import PolynomialRing, GF, QQ, ideal
p = int(sys.argv[1]) if len(sys.argv) > 1 else 0
F = QQ if p == 0 else GF(p)
R = PolynomialRing(F, 'a,b,c,d,e,m3,m4,z', order='degrevlex')
a,b,c,d,e,m3,m4,z = R.gens()
S = PolynomialRing(R, 't'); t = S.gen()
q2 = t**2+a*t+1; q3 = t**2+b*t+c; q4 = t**2+d*t+e
P = q2**5 + m3*q3**5 + m4*q4**5
eqs = [P[j] for j in range(11) if j != 5]
def res(u, v): return u.resultant(v)
nz = m3*m4*c*e*(a**2-4)*(b**2-4*c)*(d**2-4*e)*res(q2,q3)*res(q2,q4)*res(q3,q4)
I = ideal(eqs + [z*nz - 1])
G = I.groebner_basis()
print("p =", p, " dim =", I.dimension()); print(list(G)); print(I.elimination_ideal([z]).primary_decomposition() if p==0 else "")
