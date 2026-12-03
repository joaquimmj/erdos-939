"""Exact check of the Z/4, d = 8 candidate seen mod 211, 401: Tate y^2 + xy - b y = x^3 - b x^2, T=(0,0) order 4.
Generic b: gcd of 4x4 minors of {1, f_T, f_2T, f_3T} (div f = 8(kT) - 8O) in Q(b)."""
from sage.all import QQ, PolynomialRing, FractionField, PowerSeriesRing, matrix, vector, factor, EllipticCurve, gcd
import itertools
Rb = PolynomialRing(QQ, 'b'); b = Rb.gen(); K = FractionField(Rb)
def F(x, y): return y**2 + x*y - b*y - x**3 + b*x**2
E = EllipticCurve(K, [1, -b, -b, 0, 0]); T = E(0, 0); pts = {k: (k*T).xy() for k in (1, 2, 3)}
d = 8; S = PowerSeriesRing(K, 'u', default_prec=d + 2); u = S.gen()
mons = [(i, j) for j in (0, 1) for i in range(d) if 2*i + 3*j <= d]
rows = []
for k, (x0, y0) in pts.items():
    Fy = 2*y0 + x0 - b; Fx = y0 - 3*x0**2 + 2*b*x0
    if Fy != 0:
        X = x0 + u; Y = S(y0)
        for _ in range(d + 2): Y = Y - F(X, Y) / Fy
    else:
        Y = y0 + u; X = S(x0)
        for _ in range(d + 2): X = X + F(X, Y) / Fx
    assert F(X, Y).valuation() >= d
    M = matrix(K, [[(X**i * Y**j).padded_list(d)[m] for (i, j) in mons] for m in range(d)])
    ns = M.right_kernel().basis(); assert len(ns) == 1, len(ns); rows.append(ns[0])
A = matrix(K, [vector(K, [1] + [0]*(d - 1))] + rows)
mins = [A.matrix_from_columns(c).det() for c in itertools.combinations(range(d), 4)]
g = 0
for m in mins:
    if m != 0: g = gcd(g, m.numerator()) if g != 0 else m.numerator()
print('gcd of minors numerators:', factor(g))
