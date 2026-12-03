"""Pure genus-1 test (no free points): on E with a rational point T of order d, the functions f_k with
div f_k = d(kT) - d(O) lie in L(dO). A 4-term relation sum c_i f_{k_i} = 0 gives a plane model of E whose 4 coordinate
lines meet E only at one point each with contact d >= 5 -> f_i(P), P in E(Q), are 5-powerful up to finitely many primes.
For each Kubert family E_t and each 4-subset {0,k1,k2,k3}, compute gcd of the 4x4 minors (polynomial in t)."""
import sys, itertools
from sage.all import QQ, PolynomialRing, FractionField, PowerSeriesRing, matrix, gcd, EllipticCurve, factor
R = PolynomialRing(QQ, 't'); t = R.gen(); F = FractionField(R)

def kubert(d):
    if d == 5: b = c = t
    elif d == 6: b, c = t + t**2, t
    elif d == 7: b, c = t**3 - t**2, t**2 - t
    elif d == 8: b, c = (2*t - 1)*(t - 1), (2*t - 1)*(t - 1)/t
    elif d == 9: c = t**2*(t - 1); b = c*(t**2 - t + 1)
    elif d == 10:
        f = F(t); dd = f**2/(f - (f - 1)**2); c = f*dd - f; b = c*dd
    elif d == 12:
        m = (3*t - 3*t**2 - 1)/(t - 1); f = m/(1 - t); dd = m + t; c = f*(dd - 1); b = c*dd
    return F(b), F(c)

def basis(d):
    return [(i, j) for j in (0, 1) for i in range(d) if 2*i + 3*j <= d]

def vec(a, P, d, prec):
    """coefficient vector of f in L(dO) vanishing to order d at affine P=(x0,y0) on y^2+a1xy+a3y=x^3+a2x^2+a4x+a6"""
    a1, a2, a3, a4, a6 = a; x0, y0 = P
    S = PowerSeriesRing(F, 'u', default_prec=prec); u = S.gen()
    G = lambda X, Y: Y**2 + a1*X*Y + a3*Y - X**3 - a2*X**2 - a4*X - a6
    dGy = 2*y0 + a1*x0 + a3
    if dGy != 0:   # u = x - x0, solve y
        X = x0 + u; Y = S(y0)
        for _ in range(prec.bit_length() + 2):
            Y = Y - G(X, Y)/(2*Y + a1*X + a3)
            Y = Y.add_bigoh(prec)
    else:          # 2-torsion: u = y - y0, solve x
        Y = y0 + u; X = S(x0)
        for _ in range(prec.bit_length() + 2):
            X = X - G(X, Y)/(a1*Y - 3*X**2 - 2*a2*X - a4)
            X = X.add_bigoh(prec)
    B = basis(d)
    cols = [(X**i*Y**j).padded_list(d) for (i, j) in B]
    M = matrix(F, d, len(B), lambda r, c: cols[c][r])
    K = M.right_kernel_matrix()
    assert K.nrows() == 1, K.nrows()
    return K.row(0)

def run(d):
    b, c = kubert(d)
    a = (1 - c, -b, -b, F(0), F(0))
    E = EllipticCurve(F, list(a))
    T = E(0, 0)
    pts = [T*k for k in range(d)]
    tv = QQ(7)/3; Tn = EllipticCurve(QQ, [x(tv) for x in a])(0, 0); assert Tn.order() == d, Tn.order()
    V = [vector_O(d)] + [vec(a, (p[0], p[1]), d, d + 2) for p in pts[1:]]
    full = matrix(F, V).rank(); print(f'd={d}: rank of all {d} functions = {full}', flush=True)
    for S in itertools.combinations(range(1, d), 3):
        M = matrix(F, [V[0]] + [V[k] for k in S])
        g = R(0)
        for m in M.minors(4):
            g = gcd(g, R(m.numerator()))
        print(f'  subset (0,{S}): gcd of minors = {factor(g) if g != 0 else 0}', flush=True)

def vector_O(d):
    from sage.all import vector
    return vector(F, [1] + [0]*(len(basis(d)) - 1))

for d in map(int, sys.argv[1:]): run(d)
