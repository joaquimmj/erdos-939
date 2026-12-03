"""Exact: on E_b (Tate normal form, T=(0,0) of order 5) at b^2 = b + 1, the five functions 1, f1..f4
(div f_k = 5(kT) - 5O) span a 3-dim space: a 'golden' elliptic Price identity (over Q(sqrt5), j = -25/2)."""
from sage.all import QQ, PolynomialRing, NumberField, PowerSeriesRing, matrix, vector, EllipticCurve
R = PolynomialRing(QQ, 'z'); z = R.gen(); K = NumberField(z**2 - z - 1, 'b'); b = K.gen()
def F(x, y): return y**2 + (1-b)*x*y - b*y - x**3 + b*x**2
pts = {1: (K(0), K(0)), 2: (b, b**2), 3: (b, K(0)), 4: (K(0), b)}
S = PowerSeriesRing(K, 'u', default_prec=8); u = S.gen(); rows = {}
for k, (x0, y0) in pts.items():
    Fy = 2*y0 + (1-b)*x0 - b; Fx = (1-b)*y0 - 3*x0**2 + 2*b*x0
    if Fy != 0:
        X = x0 + u; Y = S(y0)
        for _ in range(8): Y = Y - F(X, Y) / Fy
    else:
        Y = y0 + u; X = S(x0)
        for _ in range(8): X = X - F(X, Y) / Fx
    assert F(X, Y).valuation() >= 6
    M = matrix(K, [[f.padded_list(5)[m] for f in [S(1), X, Y, X**2, X*Y]] for m in range(5)])
    ns = M.right_kernel().basis(); assert len(ns) == 1; rows[k] = ns[0]
A = matrix(K, [vector(K, [1, 0, 0, 0, 0])] + [rows[k] for k in (1, 2, 3, 4)])
print('rank', A.rank())
Rxy = PolynomialRing(K, 'x,y'); x, y = Rxy.gens(); mons = [Rxy(1), x, y, x**2, x*y]
f = [sum(c*m for c, m in zip(r, mons)) for r in A.rows()]
for i, fi in enumerate(f): print(f'f{i} =', fi)
ker = A.left_kernel().basis()
print('relations among (1,f1,f2,f3,f4):'); [print('  ', v) for v in ker]
# check: each relation vanishes identically modulo the curve equation
Fe = y**2 + (1-b)*x*y - b*y - x**3 + b*x**2
for v in ker: print('identity mod curve:', (sum(c*fi for c, fi in zip(v, f))).reduce([Fe]) == 0)
# divisors sanity: f_k has a single zero: check order 5 at kT via series (already imposed) and degree 5 pole at O
E = EllipticCurve(K, [1-b, -b, -b, 0, 0]); print('j', E.j_invariant(), 'T order', E(0, 0).order())
