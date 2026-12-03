"""Degree-5 low-cost 4-term identities with FIXED label sets (no continuous parameter except coefficients):
labels = X, Y, plus linear forms X - rho Y and quadratic forms X^2 + b XY + c Y^2.
(sum of k fifth powers of arbitrary rational linear forms) + (4-k deficient terms on the labels) = 0, cost <= CMAX.
k=3: Waring rank 3 over Q; k=2: rank<=2 over Q (apolar quadratic must split); k=1: fifth power; k=0: dependence.
usage: python3 deg5b.py CMAX labelspec...   labelspec: p/q (X - p/q Y) or b,c (X^2 + bXY + cY^2)"""
import sys, itertools
from math import ceil
from fractions import Fraction as Fr
from sympy import symbols, Poly, binomial, Matrix, expand, solve, Rational, roots, sqrt
X, Y, c1, c2, t = symbols('X Y c1 c2 t')
def lc(deg, e): return 0 if e == 0 or e >= 5 else deg * (1 - 1/ceil(5/e))
def coeffs(f): p = Poly(f, X, Y); return [p.coeff_monomial(X**(5-k)*Y**k) / binomial(5, k) for k in range(6)]
def cat(a, rows): return Matrix(rows, 7 - rows, lambda i, j: a[i+j])

def run(CMAX, specs):
    labs = [X, Y]; degs = [1, 1]
    for s in specs:
        if ',' in s: b, c = (Rational(x) for x in s.split(',')); labs.append(X**2 + b*X*Y + c*Y**2); degs.append(2)
        else: labs.append(X - Rational(s)*Y); degs.append(1)
    nl = len(labs)
    M = [es for es in itertools.product(range(5), repeat=nl) if sum(e*g for e, g in zip(es, degs)) == 5
         and sum(lc(g, e) for g, e in zip(degs, es)) <= CMAX]
    def cost(cb): return sum(lc(degs[k], min(e[k] for e in cb if e[k])) for k in range(nl) if any(e[k] for e in cb))
    P = {es: expand(Rational(1) * __import__('functools').reduce(lambda a, b: a*b, [L**e for L, e in zip(labs, es)], 1)) for es in M}
    out = []
    for k in (3, 2, 1, 0):
        for cb in itertools.combinations(M, 4 - k):
            if cost(cb) > CMAX or (k <= 1 and any(min(e[j] for e in cb) > 0 for j in range(nl))): continue
            cs = [1, c1, c2][:4 - k]; g = expand(sum(c * P[e] for c, e in zip(cs, cb))); a = coeffs(g)
            if k == 3:
                C = cat(a, 3); ns = C.nullspace()
                eqs = []; sols = [{}] if len(ns) == 1 else []
            elif k == 2:
                C = cat(a, 4); eqs = [C.extract([i for i in range(4) if i != r], [0, 1, 2]).det() for r in range(4)]
            elif k == 1:
                C = cat(a, 2); eqs = [C.extract([0, 1], [i, j]).det() for i, j in itertools.combinations(range(5), 2)]
            else:
                Mt = Matrix([coeffs(P[e]) for e in cb]); eqs = [Mt.extract([0, 1, 2, 3], list(cc)).det() for cc in itertools.combinations(range(6), 4)]
            eqs = [expand(e) for e in eqs]; eqs = [e for e in eqs if e != 0]
            vs = [v for v in (c1, c2) if g.has(v)]
            if k != 3:
                if not eqs: print('  degenerate', k, cb); continue
                if not vs: continue
                try: sols = solve(eqs, vs, dict=True)
                except Exception as ex: print('fail', cb, ex); continue
            for s in sols:
                if any(not v.is_rational for v in s.values()) or len(s) < len(vs) or any(v == 0 for v in s.values()): continue
                gs = expand(g.subs(s)); a2 = coeffs(gs)
                # rational Waring decomposition check
                rk = {3: 3, 2: 2, 1: 1, 0: 0}[k]
                ok = True
                if rk >= 2:
                    C = cat(a2, 6 - rk); ns = C.nullspace()
                    if len(ns) != 1: ok = False
                    else:
                        h = ns[0]; H = Poly(sum(h[j]*t**j for j in range(rk + 1)), t)
                        rs = roots(H, filter='Q'); ok = sum(rs.values()) == H.degree() and all(m == 1 for m in rs.values()) and rk - H.degree() <= 1
                if ok:
                    out.append((round(cost(cb), 3), k, cb, s)); print('FOUND', specs, out[-1], flush=True)
    return out

if __name__ == '__main__':
    CMAX = float(sys.argv[1]); r = run(CMAX, sys.argv[2:]); print('labels', sys.argv[2:], 'found', len(r), flush=True)
