#!/home/user/sage-venv/bin/python
# Genus-6 fibration of the Fermat quintic F: sum u_i^5 = 0 in the moving class (n,pa,D2) = (10,6,0) = 3H - sum of 5 skew
# lines u0 = b u3, u1 = -b^2 u2 (b^5 = -1).  Pencil of cubics G1 = u1 u3^2 + u0^2 u2, G2 = u0 u1^2 + u2^2 u3 (found by
# eliminating b; class from ../polynomial-fermat-quintic/deep, Degtyarev lattice).  Critical fibres of F -> P1.
import sys
from sage.all import QQ, GF, PolynomialRing, matrix, ideal, factor
K = QQ if len(sys.argv) < 2 else GF(int(sys.argv[1]))
R = PolynomialRing(K, 'u0,u1,u2,u3,lam', order='degrevlex'); u0,u1,u2,u3,lam = R.gens(); U = [u0,u1,u2,u3]
F = sum(u**5 for u in U); G1 = u1*u3**2 + u0**2*u2; G2 = u0*u1**2 + u2**2*u3
# check the line b=-1 (rational) lies on F, G1, G2
S = PolynomialRing(QQ,'s,t'); s,t = S.gens()
sub = {u0:-t, u1:-s, u2:s, u3:t}
print('line b=-1 on F,G1,G2:', [R(f).subs(sub) for f in (F,G1,G2)])
Jm = matrix(R, [[f.derivative(u) for u in U] for f in (F, G1, G2)])
I = R.ideal([F] + Jm.minors(3) + [G1 + lam*G2])
I = I.saturation(R.ideal([G1, G2]))[0]          # drop base locus = the 5 lines
E = I.elimination_ideal([u0,u1,u2,u3])
print('discriminant generators:', [factor(g) for g in E.gens()])
