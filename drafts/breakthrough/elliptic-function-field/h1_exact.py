"""h = 1, exact over Q(b): E_b Tate normal form y^2+(1-b)xy-by = x^3-bx^2, P=(0,0) of order 5.
f_k in L(5O)=<1,x,y,x^2,xy> with div f_k = 5(kP)-5(O), k=1..4 (and f_0 = 1).
A four-term identity among {f_0..f_4} (any 4 of the 5; all quadruples are translates of {P,2P,3P,4P})
<=> rank{f_1,f_2,f_3,f_4} <= 3.  Compute all 4x4 minors as rational functions of b and their gcd."""
from sage.all import QQ, PolynomialRing, FractionField, matrix, PowerSeriesRing, gcd, factor
R = PolynomialRing(QQ, 'b'); b = R.gen(); K = FractionField(R)
a1, a3, a2 = 1 - b, -b, -b
pts = {1: (K(0), K(0)), 2: (b, b**2), 3: (b, K(0)), 4: (K(0), b)}
N = 8
S = PowerSeriesRing(K, 't', default_prec=N); t = S.gen()
def local_y(x0, y0):
    # solve F(x0+t, y) = 0 for y = y0 + ..., Newton
    X = x0 + t; Y = S(y0)
    for _ in range(5):
        F = Y**2 + a1*X*Y + a3*Y - X**3 - a2*X**2
        dF = 2*Y + a1*X + a3
        Y = Y - F/dF
    return X, Y
rows = {}
for k, (x0, y0) in pts.items():
    X, Y = local_y(x0, y0)
    basis = [S(1), X, Y, X**2, X*Y]
    # c0 + c1 x + c2 y + c3 x^2 + xy = O(t^5)
    M = matrix(K, [[bb[i] for bb in basis] for i in range(5)])  # rows = t^i coefficient
    A = M[:, :4]; rhs = -M[:, 4]
    sol = A.solve_right(rhs)
    assert (A*sol - rhs).is_zero()
    rows[k] = list(sol.column(0)) + [K(1)]
    print(k, [factor(c.numerator())/factor(c.denominator()) if c else 0 for c in rows[k]])
Mx = matrix(K, [rows[k] for k in (1, 2, 3, 4)])
mins = Mx.minors(4)
g = 0
for m in mins: g = gcd(g, m.numerator())
print('gcd of 4x4 minors numerators:', factor(g) if g else 0)
for m in mins: print(factor(m.numerator()) if m else 0)
