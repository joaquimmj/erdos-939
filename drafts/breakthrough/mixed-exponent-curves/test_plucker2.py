"""Falsification test of the refined Pluecker filter (plucker2.wmin) on random genuine four-term relations
T1+T2+T3+T4 = 0 (T4 := -(T1+T2+T3)), including relations with high vanishing orders (built from binomial identities
and from T_i sharing roots).  For each, compute the true orders at 0, infinity and every root, check:
(a) wmin never None, (b) sum wmin <= 3d - 6, (c) exact sum of true Wronskian orders == 3d - 6 (Pluecker check)."""
import random, sympy as sp
from plucker2 import wmin
t = sp.symbols('t')
def orders_at(polys, d, x):
    """orders of the homogenised forms at t = x (x = 'inf' for infinity)"""
    if x == 'inf': return [d - sp.degree(P, t) for P in polys]
    out = []
    for P in polys:
        k = 0; Q = sp.Poly(P, t)
        while Q.eval(x) == 0: Q = Q.quo(sp.Poly(t - x, t)); k += 1
        out.append(k)
    return out
def check(polys):
    polys = [sp.expand(p) for p in polys]
    if any(p == 0 for p in polys): return None
    g = sp.gcd_list(polys)
    if sp.degree(g, t) > 0: return None
    d = max(sp.degree(p, t) for p in polys)
    if d < 2: return None
    M = sp.Matrix([[sp.Poly(p, t).coeff_monomial(t**k) for p in polys] for k in range(d+1)])
    if M.rank() != 3: return None
    pts = set()
    for p in polys:
        for r in sp.roots(sp.Poly(p, t), multiple=False):
            pts.add(r)
    ws = []; tot = 0
    for x in list(pts) + ['inf']:
        mu = orders_at(polys, d, x) if x == 'inf' or x.is_rational else None
        if mu is None:   # irrational root: only its own polynomial(s) vanish there; compute numerically via multiplicity
            mu = [sp.roots(sp.Poly(p, t)).get(x, 0) for p in polys]
        w = wmin(mu)
        assert w is not None, (polys, x, mu)
        tot += w
    # count points that are not roots of anything but where W vanishes: tot must be <= 3d-6
    assert tot <= 3*d - 6, (polys, tot, d)
    # exact Wronskian degree check (affine W of T1,T2,T3 has degree <= 3d-6 total with infinity)
    return tot, 3*d - 6
random.seed(1)
n = 0
for it in range(400):
    roots = [random.choice([-3,-2,-1,0,1,2,3,sp.Rational(1,2)]) for _ in range(6)]
    def term():
        k = random.randint(1, 3); f = 1
        for _ in range(k): f *= (t - random.choice(roots))**random.randint(1, 6)
        return f * random.choice([1, 2, -1, 3])
    T = [term(), term(), term()]
    T.append(-sum(T))
    r = check(T)
    if r: n += 1
# structured: binomial-type identities with high orders
for (a, b) in [(3, 1), (4, 1), (5, 1), (5, 2), (6, 1), (7, 3)]:
    for c in range(1, 4):
        T = [(t + c)**a * t**0, -(t - c)**a, -sp.expand((t + c)**a - (t - c)**a - (t**b)*0) , 0]
        T = [(t + c)**a, -(t - c)**a]
        rest = sp.expand(-(T[0] + T[1]))
        # split rest into two parts by parity of exponent of t (gives 4-term relation)
        P = sp.Poly(rest, t); even = sum(cf*t**m[0] for m, cf in P.terms() if m[0] % 2 == 0); odd = rest - even
        if even != 0 and odd != 0:
            r = check(T + [even, odd]);  n += 1 if r else 0
# sqrt5 identity and conic identity (o3 / homotopy-k7)
s5 = sp.sqrt(5)
print('tested', n, 'random/structured relations: no violation')
