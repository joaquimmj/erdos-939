"""h = 2, negation-symmetric configurations on Tate normal form E_b (P=(0,0) order 5), exact over Q[b,m1,m3].
A in |O + kP| : zeros of sigma = (y - y'_k - m (x - x_k))/(x - x_k), -kP = (x_k, y'_k)  (A = {Q,Q'}, Q+Q' = kP).
s_A = sigma^5 * f_k  in L(10 O), div s_A = 5A - 10 O ; write s_A = P0(x) + y P1(x); odd part (w.r.t. negation) = u P1/2.
Case S1: identity s_{A1} - s_{A1}o iota = mu (s_{A3} - s_{A3} o iota)  <=>  P1(A1) || P1(A3)  (3 equations, unknowns b,m1,m3).
usage: h2_sym.py k1 k3"""
import sys
from sage.all import QQ, PolynomialRing, matrix, factor
k1, k3 = int(sys.argv[1]), int(sys.argv[2])
R = PolynomialRing(QQ, ['b', 'm1', 'm3', 'x', 'y'], order='lex'); b, m1, m3, x, y = R.gens()
a1, a3, a2 = 1 - b, -b, -b
fk = {1: [0, 0, 1, -1, 1], 2: [-b**3, -(b-3)*b**2, (b-1)*b, -2*b, 1], 3: [b**2, -b*(b+2), (b-1)*b, b+1, 1],
      4: [-b, -2*b + 1, 1, -(b-2), 1]}
pts = {1: (R(0), R(0)), 2: (b, b**2), 3: (b, R(0)), 4: (R(0), b)}
neg = lambda P: (P[0], -P[1] - a1*P[0] - a3)
def f(k):
    c = fk[k]; return c[0] + c[1]*x + c[2]*y + c[3]*x**2 + c[4]*x*y
curve = y**2 + a1*x*y + a3*y - x**3 - a2*x**2
def reduce_y(N):
    """reduce polynomial in y modulo y^2 = -a1 x y - a3 y + x^3 + a2 x^2 ; return (N0, N1) with N = N0 + y N1"""
    ysq = -a1*x*y - a3*y + x**3 + a2*x**2
    while N.degree(y) >= 2:
        d = N.degree(y); lc = N.coefficient({y: d})
        N = N - lc*y**d + lc*y**(d-2)*ysq
    return N.coefficient({y: 0}), N.coefficient({y: 1})
def P1_of(k, m):
    xk, yk = neg(pts[k])  # -kP
    num = (y - yk - m*(x - xk))**5 * f(k)
    N0, N1 = reduce_y(num)
    S = PolynomialRing(PolynomialRing(QQ, ['b', 'm1', 'm3']), 'X'); X = S.gen()
    to = lambda p: S(p.subs(y=0).polynomial(x).change_ring(S.base_ring())) if p else S(0)
    d = (X - S.base_ring()(xk.subs(y=0)))**5
    q0, r0 = to(N0).quo_rem(d); q1, r1 = to(N1).quo_rem(d)
    assert r0 == 0 and r1 == 0, 'not exact'
    return q0, q1
q0a, q1a = P1_of(k1, m1); q0c, q1c = P1_of(k3, m3)
print('deg P1:', q1a.degree(), q1c.degree(), ' deg P0:', q0a.degree())
M = matrix([[q1a[i] for i in range(4)], [q1c[i] for i in range(4)]])
eqs = [e for e in M.minors(2) if e != 0]
T = PolynomialRing(QQ, ['b', 'm1', 'm3'], order='degrevlex')
I = T.ideal([T(e) for e in eqs])
# remove degenerate components: b(b^2-11b-1)=0 (singular), A1 = A3 or A3 = iota A1
print('dim I =', I.dimension())
J = I.saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0]
print('after removing singular fibres: dim', J.dimension())
for comp in J.minimal_associated_primes():
    print('COMP dim', comp.dimension(), comp.gens()[:6])
