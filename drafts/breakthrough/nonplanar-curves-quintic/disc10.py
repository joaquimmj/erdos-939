#!/home/user/sage-venv/bin/python
# Discriminant of the genus-6 pencil computed on the residual curves C_lam themselves (singular points ON the 5 lines
# included).  Usage: disc10.py [p]
import sys
from sage.all import QQ, GF, PolynomialRing, matrix, factor
K = QQ if len(sys.argv) < 2 else GF(int(sys.argv[1]))
R = PolynomialRing(K, 'u0,u1,u2,u3,lam', order='degrevlex'); u0,u1,u2,u3,lam = R.gens(); U = [u0,u1,u2,u3]
F = sum(u**5 for u in U); G1 = u1*u3**2 + u0**2*u2; G2 = u0*u1**2 + u2**2*u3
# exact ideal of the union of the 5 lines (points (b t, -b^2 s, s, t), b^5 = -1), by elimination
S = PolynomialRing(K, 'b,s,t,u0,u1,u2,u3', order='lex'); b,s,t,v0,v1,v2,v3 = S.gens()
E = S.ideal([b**5+1, v0-b*t, v1+b**2*s, v2-s, v3-t]).elimination_ideal([b,s,t])
Lid = R.ideal([R(str(g)) for g in E.gens()])
I = R.ideal([F, G1 + lam*G2]).saturation(Lid)[0]
J = matrix(R, [[g.derivative(u) for u in U] for g in I.gens()])
Sg = (I + R.ideal(J.minors(2))).saturation(R.ideal(U))[0]
D = Sg.elimination_ideal(U)
print('discriminant:', [factor(g) for g in D.gens()])
