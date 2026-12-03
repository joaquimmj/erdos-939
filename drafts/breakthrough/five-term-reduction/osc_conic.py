"""Osculating conic at the sextactic point P = (1 : a : 1), a^5 = -2, of X: x^5 + y^5 + z^5 = 0 (all 75 sextactic
points are in one Aut(X)-orbit, |Aut(X)| = 150). Computes rank of M_6, M_7, the conic, and the full intersection divisor."""
from sage.all import QQ, PolynomialRing, NumberField, matrix, factorial, Conic
T = PolynomialRing(QQ, 'T'); K = NumberField(T.gen()**5 + 2, 'a'); a = K.gen()
R = PolynomialRing(K, 'x,y,iy'); x, y, iy = R.gens()
J = R.ideal([x - 1, y - a, iy - 1 / a])
def D(g): return g.derivative(x) + g.derivative(y) * (-x**4 * iy**4) + g.derivative(iy) * (x**4 * iy**6)
mons = [x**2, x*y, y**2, x, y, R(1)]
rows = []; cur = [R(m) for m in mons]
for n in range(11):
    rows.append([J.reduce(c / factorial(n)) for c in cur]); cur = [D(c) for c in cur]
Mfull = matrix(K, [[K(e.constant_coefficient()) for e in r] for r in rows])
for m in range(5, 9): print('contact >=', m, ': rank', Mfull[:m].rank(), flush=True)
ker = Mfull[:6].right_kernel().basis()
print('kernel dim', len(ker))
P3 = PolynomialRing(K, 'X,Y,Z'); X, Y, Z = P3.gens()
q = sum(c * mm for c, mm in zip(ker[0], [X**2, X*Y, Y**2, X*Z, Y*Z, Z**2]))
print('conic:', q)
C = Conic(K, q); print('smooth:', C.is_smooth())
par = C.parametrization(point=[1, a, 1])[0]
print('param:', par)
F = sum(c**5 for c in par)
print('intersection pattern (multiplicities of X . C):', sorted([e * f.degree() for f, e in F.factor()]), [ (f.degree(), e) for f, e in F.factor()])
