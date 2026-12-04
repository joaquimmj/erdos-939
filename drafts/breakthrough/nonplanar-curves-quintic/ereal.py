#!/home/user/sage-venv/bin/python
# Q(sqrt5)-points and real points of the elliptic quintic E+ (equintic.py): hyperplane sections u3 = c u2 (c small
# rational), solved over K = Q(sqrt5) by elimination + factorisation.
from sage.all import QQ, NumberField, PolynomialRing, RR, matrix
x = PolynomialRing(QQ, 'x').gen(); K = NumberField(x**2 + x - 1, 'r5', embedding=RR(0.618)); a = K.gen(); e = -1 - a
R = PolynomialRing(K, 'u0,u1', order='lex'); u0, u1 = R.gens()
pts = set(); nreal = 0; ntot = 0
for c in sorted(set([QQ(i)/j for i in range(-8, 9) for j in range(1, 5)])):
    u2, u3 = R(1), R(c)
    I = R.ideal([u0*u1**2 + u0**2*u2 + u2**2*u3 + u1*u3**2, u1**2*u2 + u0*u2**2 + a*(u0*u1*u3 + u3**3),
                 u1**3 + u0*u1*u2 - a*(u0**2*u3 + u2*u3**2), u0**2*u1 + e*(u2**3 + u1*u2*u3) + u0*u3**2,
                 u0**3 - e*(u1*u2**2 + u1**2*u3) + u0*u2*u3])
    if I.dimension() != 0: continue
    G = I.groebner_basis(); f = [g for g in G if g.variables() == (u1,)][0]
    fu = f.univariate_polynomial()
    ntot += 1; nreal += len(fu.change_ring(RR).roots()) if False else len([r for r in fu.roots(ring=__import__('sage.all', fromlist=['AA']).AA)]) if False else 0
    for r, m in fu.roots():
        sub = [g.subs({u1: r}) for g in G]
        lin = [g for g in sub if g != 0 and g.degree() == 1]
        if lin: pts.add((c, -lin[0].constant_coefficient()/lin[0].monomial_coefficient(u0), r))
    # real points: roots of the embedded polynomial
    fr = fu.change_ring(RR); nreal += len(fr.roots())
print('sections tried', ntot, ' total real roots (u1-coordinate) found', nreal)
print('K-points (u3/u2 = c, u0, u1) with u2 = 1:', pts)
