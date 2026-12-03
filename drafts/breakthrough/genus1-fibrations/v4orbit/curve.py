from sage.all import *
R = PolynomialRing(QQ, 'lam,a'); lam, a = R.gens()
f = -5*lam*a**4 + 3*a**5 + 10*lam*a**3 - 5*a**4 + lam**3 - 5*lam**2*a + lam**2
print(factor(f))
C = Curve(f); print('geometric genus', C.genus())
Ra = PolynomialRing(QQ, 'x'); x = Ra.gen()
pts = set()
for q in range(1, 60):
    for p_ in range(-200, 201):
        if gcd(p_, q) != 1: continue
        l = QQ(p_)/q
        g = f(l, x)
        for r, _ in g.roots(): pts.add((l, r))
print(sorted(pts, key=lambda t: t[0].height()))
