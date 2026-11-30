"""Symmetric Price-type identities, found by hashing (any number of non-free roots, rational roots).
An involution s of binary forms that keeps {0, infinity} free: A) f(X, Y) -> f(-X, Y), B) f(X, Y) -> f(cY, X).
If  f + eps*s(f) = mu * (g + eps*s(g))  for two forms f, g whose non-free roots are rational with multiplicity >= R,
then f, eps s(f), -mu g, -mu eps s(g) is a four-term identity over Q, hence (X = x^R, Y = y^R) an infinite family
for r = R (constants absorbed as in Price's construction). The projection halves the number of conditions, which is how
the sqrt(5) identity of notes/o3_identities.md arises (type A). We hash the normalised projection of every form
X^a Y^b prod (qX - pY)^e over a box of roots and exponents and report collisions between unrelated forms.
usage: identities_sym.py R H maxroots dmax [cs]   (cs: comma-separated c for type B, e.g. 1,2,3,-1)"""
import sys, itertools
from fractions import Fraction
from math import gcd, comb
R_, H, KR, DMAX = (int(a) for a in sys.argv[1:5])
CS = [Fraction(c) for c in sys.argv[5].split(',')] if len(sys.argv) > 5 else []

def polymul(u, v):
    w = [0] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        if a:
            for j, b in enumerate(v): w[i+j] += a*b
    return w
def lin_pow(p, q, e):     # (qX - pY)^e as coefficients of X^k Y^(e-k), k = 0..e
    return [comb(e, k) * q**k * (-p)**(e-k) for k in range(e+1)]
def normalise(v):
    g = 0
    for x in v: g = gcd(g, x)
    if g == 0: return None
    v = [x // g for x in v]
    s = next(x for x in v if x)
    return tuple(-x for x in v) if s < 0 else tuple(v)

roots = sorted({Fraction(p, q) for q in range(1, H+1) for p in range(-H, H+1) if p and gcd(p, q) == 1})
def forms():
    for k in range(1, KR+1):
        for rs in itertools.combinations(roots, k):
            for es in itertools.product(range(R_, R_+5), repeat=k):
                core = [1]
                for r, e in zip(rs, es): core = polymul(core, lin_pow(r.numerator, r.denominator, e))
                dc = len(core) - 1
                for d in range(dc, DMAX+1):
                    for a in range(d - dc + 1):
                        b = d - dc - a
                        yield (rs, es, a, b), [0]*a + core + [0]*b      # X^a Y^b * core, index = power of X
from sympy import symbols, Poly, gcd as pgcd, Rational
TX = symbols('t')
def as_poly(v): return Poly(list(reversed([Rational(x) for x in v])), TX)     # t = X/Y, index = power of X
def sigma(typ, v):
    d = len(v) - 1
    if typ == 'A': return [(-1)**k * x for k, x in enumerate(v)]
    c = Fraction(typ[1:]); return [c**(d-j) * v[d-j] for j in range(d+1)]
def genuine(typ, eps, v1, v2):
    """four terms f, eps s f, -mu g, -mu eps s g: relation exact, no common root (0 and infinity included), no vanishing subsum"""
    p1 = [Fraction(x) + eps * y for x, y in zip(v1, sigma(typ, v1))]; p2 = [Fraction(x) + eps * y for x, y in zip(v2, sigma(typ, v2))]
    k = next(i for i, x in enumerate(p2) if x); mu = p1[k] / p2[k]
    if any(x != mu * y for x, y in zip(p1, p2)): return False
    T = [[Fraction(x) for x in v1], [eps * x for x in sigma(typ, v1)], [-mu * x for x in v2], [-mu * eps * x for x in sigma(typ, v2)]]
    d = len(v1) - 1
    if min(next(i for i, x in enumerate(t) if x) for t in T) > 0: return False                 # all divisible by Y... (X^0 coefficient)
    if min(d - max(i for i, x in enumerate(t) if x) for t in T) > 0: return False             # all divisible by X... (top)
    g = as_poly(T[0])
    for t in T[1:]: g = pgcd(g, as_poly(t))
    if g.degree() > 0: return False
    for k in (1, 2, 3):
        for sub in itertools.combinations(range(4), k):
            if all(sum(T[i][j] for i in sub) == 0 for j in range(d+1)): return False
    return True
tables = {}; vec_of = {}
hits = 0
for key, v in forms():
    d = len(v) - 1
    projs = [('A', eps, [x + eps * (-1)**k * x for k, x in enumerate(v)]) for eps in (1, -1)]
    for c in CS:      # (s f)_j = c^(d-j) f_(d-j); clear denominators
        den = c.denominator ** d
        for eps in (1, -1):
            projs.append((f'B{c}', eps, [v[j] * den + eps * int(c**(d-j) * den) * v[d-j] for j in range(d+1)]))
    for typ, eps, pv in projs:
        nv = normalise(pv)
        if nv is None: continue
        h = (typ, eps, nv)
        old = tables.get(h)
        if old is None: tables[h] = key; vec_of[key] = v; continue
        rs1, es1, a1, b1 = old; rs2, es2, a2, b2 = key
        # trivial: g = s(f) (same projection up to sign). A: roots negated, same a, b. B: roots c/rho, a <-> b.
        if typ == 'A' and sorted(-r for r in rs1) == sorted(rs2) and (a1, b1) == (a2, b2) and sorted(zip([-r for r in rs1], es1)) == sorted(zip(rs2, es2)): continue
        if typ.startswith('B'):
            c = Fraction(typ[1:])
            if sorted(zip([c / r for r in rs1], es1)) == sorted(zip(rs2, es2)) and (a1, b1) == (b2, a2): continue
        if not genuine(typ, eps, vec_of[old], v): continue
        hits += 1
        if hits <= 50: print('IDENTITY', typ, 'eps', eps, 'd', d, old, key, flush=True)
print(f'R={R_} H={H} maxroots={KR} dmax={DMAX} cs={sys.argv[5] if CS else "-"}: {len(tables)} projections, {hits} genuine identities', flush=True)
