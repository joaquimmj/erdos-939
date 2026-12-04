#!/home/user/sage-venv/bin/python
# Analyse members Q_t = q1 + t q2 (or q2 if t = oo) of the D4 pencil in |2H - L - L'|: Q-components, singular schemes,
# geometric genus (Singular normal.lib genus).  Usage: d4member.py t1 t2 ...
import sys
from sage.all import QQ, PolynomialRing, matrix, singular
R = PolynomialRing(QQ, 'u0,u1,u2,u3'); u0,u1,u2,u3 = U = R.gens()
F = sum(u**5 for u in U); q1 = u0**2 - u1**2 - u2**2 + u3**2; q2 = u1*u2 - u0*u3
IL = R.ideal([u0+u1, u2+u3]).intersection(R.ideal([u0+u2, u1+u3]))
singular.lib('normal.lib')
for a in sys.argv[1:]:
    Q = q2 if a == 'oo' else q1 + QQ(a)*q2
    I = R.ideal([Q, F]).quotient(IL)
    print('t =', a, 'Q =', Q.factor(), ' residual HP', I.hilbert_polynomial(), flush=True)
    for P in I.primary_decomposition():
        Pr = P.radical()
        Jm = matrix(R, [[g.derivative(u) for u in U] for g in Pr.gens()])
        Sg = (Pr + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        g = singular.genus(singular(Pr)) if Pr.dimension() == 2 else None
        print('   comp HP', P.hilbert_polynomial(), 'reduced', P == Pr, 'sing len', Sg.hilbert_polynomial(), 'sing pts',
              Sg.radical().hilbert_polynomial(), 'genus(Singular)', g, 'lowdeg', [h for h in Pr.gens() if h.degree() <= 2], flush=True)
