"""G1 framework test: E_b (Tate normal form, T=(0,0) of order 5), f_k in L(5O) with div f_k = 5(kT) - 5O.
Basis of L(5O): 1, x, y, x^2, xy.  Question: is some 4-subset of {f_0=1, f_1..f_4} linearly dependent (for some b)?"""
from sage.all import QQ, PolynomialRing, FractionField, PowerSeriesRing, matrix, factor
Rb = PolynomialRing(QQ, 'b'); b = Rb.gen(); K = FractionField(Rb)
# E: y^2 + (1-b) x y - b y = x^3 - b x^2
def F(x, y): return y**2 + (1-b)*x*y - b*y - x**3 + b*x**2
pts = {1: (K(0), K(0)), 2: (b, b**2), 3: (b, K(0)), 4: (K(0), b)}
for k, (x0, y0) in pts.items(): assert F(x0, y0) == 0
S = PowerSeriesRing(K, 'u', default_prec=8); u = S.gen()
rows = {}
for k, (x0, y0) in pts.items():
    # local parameter u = x - x0 if dF/dy != 0 there, else u = y - y0
    Fy = 2*y0 + (1-b)*x0 - b; Fx = (1-b)*y0 - 3*x0**2 + 2*b*x0
    if Fy != 0:
        X = x0 + u; Y = S(y0)
        for _ in range(8): Y = Y - F(X, Y) / Fy   # Newton with frozen derivative (converges u-adically)
    else:
        Y = y0 + u; X = S(x0)
        for _ in range(8): X = X - F(X, Y) / (-Fx) * (-1)
    assert F(X, Y).valuation() >= 6, k
    basis = [S(1), X, Y, X**2, X*Y]
    M = matrix(K, [[f.padded_list(5)[m] for f in basis] for m in range(5)])  # orders 0..4 must vanish
    ns = M.right_kernel().basis()
    assert len(ns) == 1, (k, len(ns))
    rows[k] = ns[0]
V = [vector_ for vector_ in [None]]
from sage.all import vector
vecs = [vector(K, [1, 0, 0, 0, 0])] + [rows[k] for k in (1, 2, 3, 4)]
A = matrix(K, vecs)
print('rank of {1,f1..f4}:', A.rank())
import itertools
for sub in itertools.combinations(range(5), 4):
    m = A.matrix_from_rows(sub)
    mins = [m.matrix_from_columns(c).det() for c in itertools.combinations(range(5), 4)]
    g = 0
    for x in mins: g = x.numerator().gcd(g) if g != 0 else x.numerator()
    print(sub, 'gcd of 4x4 minors numerators:', factor(g) if g != 0 else 0)
for k in (1, 2, 3, 4): print(k, rows[k])
