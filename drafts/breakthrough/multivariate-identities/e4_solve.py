# Solve the E4 survivor exactly: (t-r0)^6 + l2 (t-r1)^6 + l3 (t+1)^3 + l4 t^3 (t-sg)^3 = 0
from sage.all import QQ, PolynomialRing, ideal, NumberField, QQbar
P = PolynomialRing(QQ, 'r0,r1,sg,l2,l3,l4,w', order='lex'); r0, r1, sg, l2, l3, l4, w = P.gens()
Pt = PolynomialRing(P, 't'); t = Pt.gen()
for SG in [-5, QQ(-5)/4]:
    F = (t - r0)**6 + l2*(t - r1)**6 + l3*(t + 1)**3 + l4*t**3*(t - SG)**3
    I = ideal([c for c in F.list()] + [sg - SG, 1 - w*l2*l3*l4*(r0-r1)*r0*r1*(r0+1)*(r1+1)*(r0-SG)*(r1-SG)])
    for sol in I.variety(QQbar):
        if sol[l2]*sol[l3]*sol[l4] == 0 or sol[r0] == sol[r1]: continue
        print('sg =', SG, {k: (v.minpoly(), v) for k, v in sol.items() if k not in (sg, w)})
