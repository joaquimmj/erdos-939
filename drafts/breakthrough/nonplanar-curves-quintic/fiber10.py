#!/home/user/sage-venv/bin/python
# Analyse the singular fibre lam = 1 of the genus-6 pencil (pencil10.py): components, degrees, singularities, genera.
from sage.all import QQ, PolynomialRing, matrix, Curve, ProjectiveSpace
R = PolynomialRing(QQ, 'u0,u1,u2,u3'); u0,u1,u2,u3 = U = R.gens()
F = sum(u**5 for u in U); G1 = u1*u3**2 + u0**2*u2; G2 = u0*u1**2 + u2**2*u3
I = R.ideal([F, G1 + G2]).saturation(R.ideal([G1, G2]))[0]
print('residual: dim', I.dimension(), 'hilbert poly', I.hilbert_polynomial())
for P in I.primary_decomposition():
    print('component: hilbert', P.hilbert_polynomial(), 'prime?', P.is_prime(), 'gens', P.gens()[:6])
    Q = P.radical()
    J = matrix(R, [[g.derivative(u) for u in U] for g in Q.gens()])
    Sg = (Q + R.ideal(J.minors(2))).saturation(R.ideal(U))[0]
    print('  singular scheme hilbert poly (length):', Sg.hilbert_polynomial(), ' radical:', Sg.radical().hilbert_polynomial())
