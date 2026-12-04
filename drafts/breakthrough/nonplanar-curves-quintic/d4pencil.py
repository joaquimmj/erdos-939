#!/home/user/sage-venv/bin/python
# D4-semi-invariant pencil Q_t = q1 + t q2 in |2H - L - L'| (d4quad.py): discriminant of the residual octics C_t
# (exact over Q), then for each singular member: decomposition, singular scheme, geometric genus.
from sage.all import QQ, PolynomialRing, matrix, factor, singular
R = PolynomialRing(QQ, 'u0,u1,u2,u3,t', order='degrevlex'); u0,u1,u2,u3,t = R.gens(); U = [u0,u1,u2,u3]
F = sum(u**5 for u in U); q1 = u0**2 - u1**2 - u2**2 + u3**2; q2 = u1*u2 - u0*u3
IL = R.ideal([u0+u1, u2+u3]).intersection(R.ideal([u0+u2, u1+u3]))
I = R.ideal([q1 + t*q2, F]).quotient(IL)
Jm = matrix(R, [[g.derivative(u) for u in U] for g in I.gens()])
Sg = (I + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
E = Sg.elimination_ideal(U)
print('discriminant in t:', [factor(g) for g in E.gens()], flush=True)
I2 = R.ideal([q2, F]).quotient(IL)
Jm2 = matrix(R, [[g.derivative(u) for u in U] for g in I2.gens()])
print('t = oo member singular scheme HP:', (I2 + R.ideal(Jm2.minors(2))).saturation(R.ideal(U))[0].hilbert_polynomial())
