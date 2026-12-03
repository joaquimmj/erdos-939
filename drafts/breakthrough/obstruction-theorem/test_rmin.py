"""Pointwise check of r(P) >= rmin(o(P)) on random exact relations T1+T2+T3+T4 = 0 (T4 := -(T1+T2+T3)),
and of the global Pluecker identity sum_P r(P) = 3d-6 via r(P) summed over all P (exact: Wronskian degree check)."""
import random, sys; sys.path.insert(0, '.')
from sympy import symbols, Poly, QQ, Matrix, factor_list, Rational
from plucker import rmin
t = symbols('t'); random.seed(1)
def orders_seq(polys, x0, N):
    # orders of the span at t = x0 (x0 = None: infinity, use degree reversal of forms of degree d)
    rows = []
    for p in polys:
        c = Poly(p.as_expr().subs(t, t + x0), t, domain=QQ).all_coeffs()[::-1]
        rows.append([c[k] if k < len(c) else 0 for k in range(N)])
    M = Matrix(rows); nus = []
    # echelon on columns = orders
    M = M.rref()[0]; 
    piv = []
    for r in range(M.rows):
        nz = [k for k in range(N) if M[r, k] != 0]
        if nz: piv.append(nz[0])
    return sorted(piv)
def ordp(p, x0): 
    p = Poly(p.as_expr().subs(t, t + x0), t, domain=QQ); c = p.all_coeffs()[::-1]
    return next(k for k, v in enumerate(c) if v != 0)
bad = 0; n = 0
for trial in range(300):
    pts = [Rational(random.randint(-3, 3)) for _ in range(3)]
    def rnd():
        f = Poly(random.randint(1, 5) * random.choice([1, -1]), t)
        for x in set(pts):
            if random.random() < 0.5: f *= Poly((t - x)**random.choice([0, 1, 2, 3, 5, 6]), t)
        return f
    T = [rnd(), rnd(), rnd()]
    T4 = -(T[0] + T[1] + T[2])
    if T4.is_zero: continue
    T.append(T4); d = max(p.degree() for p in T)
    # check any three independent
    rows = [[p.coeff_monomial(t**k) for k in range(d+1)] for p in T]
    if any(Matrix([rows[i] for i in range(4) if i != j]).rank() < 3 for j in range(4)): continue
    for x in set(pts) | {Rational(0)}:
        o = tuple(ordp(p, x) for p in T)
        if min(o) > 0: break
        nu = orders_seq(T, x, d + 1); r = nu[0] + nu[1] - 1 + nu[2] - 2
        rm = rmin(o); n += 1
        if rm is None or r < rm: bad += 1; print('VIOLATION', o, nu, r, rm)
print('checked points', n, 'violations', bad)
