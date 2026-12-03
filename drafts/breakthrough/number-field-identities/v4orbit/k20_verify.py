"""NEW (?) V4-orbit identity, K = 20, d = 26 (found mod p by v4scan.py n = 5, reconstructed, verified EXACTLY here).
w^4 = -125/3,  P(t) = t^5 + w t^4 - (6/5) w^2 t^3 + (18/25) w^3 t^2 - 3 t + w/5,  F(X, Y) = Y P(X, Y)^5.
Character chi = (-1, -1):  F - F(-X,Y) - F(Y,X) + F(Y,-X)... we simply check rank 3 of the four V4 images."""
from sage.all import QQ, PolynomialRing, NumberField, matrix
x = PolynomialRing(QQ, 'x').gen()
K = NumberField(3*x**4 + 125, 'w'); w = K.gen()
R = PolynomialRing(K, 'X,Y'); X, Y = R.gens()
P = X**5 + w*X**4*Y - QQ(6)/5*w**2*X**3*Y**2 + QQ(18)/25*w**3*X**2*Y**3 - 3*X*Y**4 + w/5*Y**5
F = Y * P**5
imgs = [F, F(-X, Y), F(Y, X), F(Y, -X)]
mons = sorted(set(m for G in imgs for m in G.monomials()))
M = matrix(K, [[G.monomial_coefficient(m) for m in mons] for G in imgs])
print('rank', M.rank())
ker = M.left_kernel().basis(); print('relation', ker)
S = sum(c * G for c, G in zip(ker[0], imgs)); print('exact sum == 0:', S == 0)
print('P squarefree:', P.subs(Y=1).univariate_polynomial().is_squarefree() if hasattr(P,'subs') else None)
Pt = PolynomialRing(K, 't'); t = Pt.gen(); p = Pt(P.subs(Y=1).polynomial(X)) if False else sum(P.monomial_coefficient(X**i*Y**(5-i))*t**i for i in range(6))
print('P(t) factorisation over K:', p.factor())
print('gcd with images:', p.gcd(p(-t)), p.gcd(Pt(list(reversed(list(p))))), p.gcd(Pt(list(reversed(list(p))))(-t)))
print('Galois closure / field: disc of K', K.discriminant(), 'subfields', [f[0].defining_polynomial() for f in K.subfields()])
