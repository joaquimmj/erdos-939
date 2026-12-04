"""Exact model for pure genus-1 four-term relations with h = 2 (d = 10) on Tate curves with a 5-torsion point.
(Follows elliptic-function-field/NOTES.md and the completeness-critic h=2 mod-p scan; independent exact code.)

E_b : y^2 + (1-b) x y - b y = x^3 - b x^2,  T = (0,0) of order 5;  kT: T=(0,0), 2T=(b,b^2), 3T=(b,0), 4T=(0,b).
Over Qbar (translation), each term is s in L(10 O) with div s = 5 A - 10 O, A effective of degree 2, sum(A) = kT.
  k = 0 : A = {Q,-Q},          s = (x - a)^5                      (a = oo: s = 1)
  k != 0: A = {Q, kT-Q},       s = (l/(x - x_kT))^5 * chi_k,   l = (y - y_{-kT}) - mu (x - x_{-kT}),
          div chi_k = 5 kT - 5 O                                  (mu = oo: s = chi_k)
s is returned as its coordinate vector in the basis x^0..x^5, y x^0..y x^3 of L(10 O).
"""
from sage.all import QQ, PolynomialRing, FractionField, PowerSeriesRing, matrix, vector

R0 = PolynomialRing(QQ, 'b'); b = R0.gen()
PTS = {1: (R0(0), R0(0)), 2: (b, b**2), 3: (b, R0(0)), 4: (R0(0), b)}

def curve_F(x, y, bb):
    return y**2 + (1 - bb)*x*y - bb*y - x**3 + bb*x**2

def chi(k):
    """coefficients (c1,cx,cy,cx2,cxy) over Q(b) of the function in L(5O) with divisor 5kT - 5O"""
    K = FractionField(R0); x0, y0 = PTS[k]
    S = PowerSeriesRing(K, 't', default_prec=7); t = S.gen()
    # y = y0 + sum c_i t^i solving F(x0+t, y) = 0 (x - x0 is a local parameter at every kT)
    y = S(y0)
    for _ in range(8):
        Fv = curve_F(x0 + t, y, K(b)); dF = 2*y + (1 - b)*(x0 + t) - b
        y = (y - Fv/dF).add_bigoh(7)
    X = x0 + t
    mons = [S(1), X, y, X**2, X*y]
    M = matrix(K, [[m[i] for i in range(5)] for m in mons]).transpose()
    ker = M.right_kernel().basis()
    assert len(ker) == 1
    v = ker[0]; den = 1
    from sage.all import lcm
    den = lcm([c.denominator() for c in v]); v = [R0(c*den) for c in v]
    from sage.all import gcd
    g = gcd(v); return [c//g for c in v]

def reduce_xy(f, x, y, bb):
    """f in A[x,y] -> (p, q) with f = p(x) + y q(x) mod curve"""
    A = f.parent()
    # y^2 = -(1-b) x y + b y + x^3 - b x^2
    while f.degree(y) >= 2:
        d = f.degree(y)
        lead = f.coefficient({y: d}) if False else None
        # replace y^2 iteratively
        f = sum(c * (y**(e % 2)) * (( -(1 - bb)*x*y + bb*y + x**3 - bb*x**2)**(e//2)) * x**ex
                for (ex, e), c in f.dict().items()) if False else _red(f, x, y, bb)
    return f

def _red(f, x, y, bb):
    rep = -(1 - bb)*x*y + bb*y + x**3 - bb*x**2
    while f.degree(y) >= 2:
        out = f.parent()(0)
        for m, c in zip(f.monomials(), f.coefficients()):
            e = m.degree(y); mx = m // (y**e)
            out += c * mx * y**(e % 2) * rep**(e // 2)
        f = out
    return f

def term_ring(names):
    return PolynomialRing(QQ, ['b'] + names + ['x', 'y'], order='degrevlex')

def s_vector(k, param, Rg):
    """coordinate vector (10 entries in Rg) of s for class k with affine parameter `param` (an element of Rg) or None (=oo)"""
    bb = Rg('b'); x = Rg('x'); y = Rg('y')
    if k == 0:
        f = (x - param)**5 if param is not None else Rg(1)
    else:
        c = [Rg(ci.subs(b=bb)) if hasattr(ci, 'subs') else Rg(ci) for ci in chi(k)]
        c = [Rg(str(ci)) for ci in chi(k)]
        ch = c[0] + c[1]*x + c[2]*y + c[3]*x**2 + c[4]*x*y
        xm, ym = PTS[(5 - k) % 5]; xm = Rg(str(xm)); ym = Rg(str(ym)); xk = Rg(str(PTS[k][0]))
        if param is None:
            f = ch
        else:
            l = (y - ym) - param*(x - xm)
            F = _red(l**5 * ch, x, y, bb)
            # exact division of both components by (x - xk)^5
            P0 = F.subs(y=0); Q0 = (F - P0) // y
            assert P0 + y*Q0 == F
            D = (x - xk)**5
            Du = D.polynomial(x)
            P1, r1 = P0.polynomial(x).quo_rem(Du); Q1, r2 = Q0.polynomial(x).quo_rem(Du)
            assert r1 == 0 and r2 == 0, (k, r1, r2)
            f = Rg(P1(x)) + y*Rg(Q1(x))
    f = _red(f, x, y, bb)
    vec = [f.coefficient({x: i, y: 0}) for i in range(6)] + [f.coefficient({x: i, y: 1}) for i in range(4)]
    # sanity: no other monomials
    assert f == sum(vec[i]*x**i for i in range(6)) + y*sum(vec[6+i]*x**i for i in range(4))
    return vec

if __name__ == '__main__':
    for k in range(1, 5): print(k, chi(k))
    Rg = term_ring(['m'])
    for k in range(5):
        v = s_vector(k, Rg('m'), Rg); print(k, [str(c)[:60] for c in v[:3]])
    # numeric sanity: divisor check at random b, mu over GF(p): s vanishes to order 5 at its zeros (checked via resultant later)
