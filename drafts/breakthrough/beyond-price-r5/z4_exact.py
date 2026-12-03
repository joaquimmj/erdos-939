"""Exact over Q at b = -1/2: Tate curve y^2 + xy - b y = x^3 - b x^2, T = (0,0) of order 4.
f_k in L(8O), div f_k = 8(kT) - 8(O).  Test linear dependency of {1, f_1, f_2, f_3}, print the relation."""
import sys, itertools
from sage.all import QQ, PowerSeriesRing, matrix, vector, EllipticCurve, PolynomialRing
b = QQ(sys.argv[1]) if len(sys.argv) > 1 else QQ(-1)/2; d = 8
def F(x, y): return y**2 + x*y - b*y - x**3 + b*x**2
E = EllipticCurve(QQ, [1, -b, -b, 0, 0]); T = E(0, 0); assert T.order() == 4
S = PowerSeriesRing(QQ, 'u', default_prec=d + 2); u = S.gen()
mons = [(i, j) for j in (0, 1) for i in range(d) if 2*i + 3*j <= d]
rows = []
for k in (1, 2, 3):
    x0, y0 = (k*T).xy(); Fy = 2*y0 + x0 - b; Fx = y0 - 3*x0**2 + 2*b*x0
    if Fy != 0:
        X = (x0 + u).add_bigoh(d + 1); Y = S(y0).add_bigoh(d + 1)
        for _ in range(d + 2): Y = Y - F(X, Y) / Fy
    else:
        Y = (y0 + u).add_bigoh(d + 1); X = S(x0).add_bigoh(d + 1)
        for _ in range(d + 2): X = X - F(X, Y) / Fx
    assert F(X, Y).valuation() >= d
    M = matrix(QQ, [[(X**i * Y**j).padded_list(d)[m] for (i, j) in mons] for m in range(d)])
    ns = M.right_kernel().basis(); assert len(ns) == 1; rows.append(ns[0])
A = matrix(QQ, [vector(QQ, [1] + [0]*(d - 1))] + rows)
print('b =', b, 'rank of {1,f1,f2,f3}:', A.rank())
R = PolynomialRing(QQ, 'x,y'); x, y = R.gens(); f = [sum(c*x**i*y**j for c, (i, j) in zip(r, mons)) for r in A.rows()]
for i, fi in enumerate(f): print(f' f{i} =', fi)
for v in A.left_kernel().basis():
    print(' relation', v, ' zero mod curve:', sum(c*fi for c, fi in zip(v, f)).reduce([R(F(x, y))]) == 0)
Em = E.minimal_model(); print('E:', Em.a_invariants(), 'conductor', E.conductor(), 'torsion', E.torsion_subgroup().invariants())
print('analytic rank', E.analytic_rank(algorithm='pari'))
