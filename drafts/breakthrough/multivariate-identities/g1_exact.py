"""Exact check over Q of a G1 torsion configuration: E_t (Kubert N), sections in L(nO) with divisors 6*(kT) etc.
usage: g1_exact.py N t_num t_den  'k1:m1,k2:m2;...'  (divisors separated by ';', sum s must be 0)"""
import sys
from sage.all import QQ, EllipticCurve, PowerSeriesRing, matrix, vector, factor, gcd, lcm
N = int(sys.argv[1]); t = QQ(int(sys.argv[2])) / int(sys.argv[3])
DIVS = [dict((int(a), int(b)) for a, b in (x.split(':') for x in D.split(','))) for D in sys.argv[4].split(';')]
if N == 5: b, c = t, t
elif N == 6: b, c = t + t*t, t
elif N == 7: b, c = t**3 - t*t, t*t - t
elif N == 8: b, c = (2*t-1)*(t-1), (2*t-1)*(t-1)/t
elif N == 9: c = t*t*(t-1); b = c*(t*t-t+1)
elif N == 10: q = t*t-3*t+1; b, c = t**3*(t-1)*(2*t-1)/q**2, -t*(t-1)*(2*t-1)/q
elif N == 12: b, c = t*(2*t-1)*(2*t*t-2*t+1)*(3*t*t-3*t+1)/(t-1)**4, -t*(2*t-1)*(3*t*t-3*t+1)/(t-1)**3
E = EllipticCurve(QQ, [1-c, -b, -b, 0, 0]); T = E(0, 0)
print('E =', E.a_invariants(), ' order(T) =', T.order(), ' j =', E.j_invariant(), ' cond =', E.conductor().factor())
a1, a2, a3 = 1-c, -b, -b
n = sum(DIVS[0].values()); assert all(sum(D.values()) == n for D in DIVS)
assert all(sum(k*m for k, m in D.items()) % N == 0 for D in DIVS)
mons = [(i, j) for j in (0, 1) for i in range(n) if 2*i + 3*j <= n]
S = PowerSeriesRing(QQ, 'u', default_prec=n + 2); u = S.gen()
def F(X, Y): return Y**2 + a1*X*Y + a3*Y - X**3 - a2*X**2
def local(P, m):
    x0, y0 = P.xy(); Fy = 2*y0 + a1*x0 + a3; Fx = a1*y0 - 3*x0**2 - 2*a2*x0
    if Fy != 0:
        X = x0 + u; Y = S(y0)
        for _ in range(m + 2): Y = (Y - F(X, Y)/Fy).add_bigoh(m)
    else:
        Y = y0 + u; X = S(x0)
        for _ in range(m + 2): X = (X + F(X, Y)/Fx).add_bigoh(m)
    return X, Y
vecs = []
for D in DIVS:
    allowed = [mn for mn in mons if 2*mn[0] + 3*mn[1] <= n - D.get(0, 0)]
    rows = []
    for k, m in D.items():
        if k == 0: continue
        X, Y = local(k*T, m)
        cols = [((X**i) * (Y**j)).padded_list(m) for (i, j) in allowed]
        rows += [[cl[o] for cl in cols] for o in range(m)]
    K = matrix(QQ, rows).right_kernel() if rows else None
    if K is None: v = [QQ(0)]*len(allowed); v[allowed.index((0, 0))] = 1
    else:
        assert K.dimension() == 1, K.dimension(); v = list(K.basis()[0])
    d = dict(zip(allowed, v)); vecs.append(vector(QQ, [d.get(mn, 0) for mn in mons]))
M = matrix(QQ, vecs)
print('monomials x^i y^j:', mons)
for D, v in zip(DIVS, vecs): print('  section', D, ':', v)
print('rank =', M.rank())
for rel in M.left_kernel().basis():
    den = lcm([x.denominator() for x in rel]); rel = rel*den; g = gcd([x.numerator() for x in rel]); rel = rel/g
    print('relation coefficients:', rel, [factor(x) if x else 0 for x in rel])
print('rank E(Q) (analytic/2-descent):', E.rank(only_use_mwrank=False) if True else None)
print('gens:', E.gens())
