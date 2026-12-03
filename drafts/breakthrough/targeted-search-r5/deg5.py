"""Degree-5 classification of low-cost 4-term identities for r = 5 over rational labels.
A relation: (sum of k fifth powers of rational linear forms, cost 0) + (4-k 'deficient' terms) = 0.
Deficient terms: c * X^a Y^b (X-Y)^c (X-rho Y)^d, degree 5, all exponents <= 4 (rho a free parameter).
Cost of a relation = sum over labels of (1 - 1/ceil(5/emin)), must be <= CMAX (F has 32/15 = 2.1333).
k = 2: g = A + c B has Waring rank <= 2 over Q;  k = 1: A + c B + c' C is a fifth power;  k = 0: 4 terms dependent.
Solved exactly with sympy (groebner / solve), then filtered for rationality.  usage: python3 deg5.py [CMAX]"""
import sys, itertools
from math import ceil
from sympy import symbols, Poly, binomial, Matrix, expand, groebner, solve, Rational, roots, nsimplify
X, Y, rho, c1, c2, t = symbols('X Y rho c1 c2 t')
CMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 2.134
def lc(e): return 0 if e == 0 or e >= 5 else 1 - 1/ceil(5/e)
def monos(nl):
    for es in itertools.product(range(5), repeat=nl):
        if sum(es) == 5 and sum(lc(e) for e in es) <= CMAX: yield es
def cost(terms, nl):
    s = 0
    for k in range(nl):
        pos = [e[k] for e in terms if e[k]]
        if pos: s += lc(min(pos))
    return s
def poly_of(es, labs):
    f = 1
    for e, L in zip(es, labs): f *= L**e
    return expand(f)
def coeffs(f): p = Poly(f, X, Y); return [p.coeff_monomial(X**(5-k)*Y**k) / binomial(5, k) for k in range(6)]
def cat(a, rows): return Matrix(rows, 6 - rows + 1, lambda i, j: a[i+j])

found = []
NLS = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [3, 4]
for nl in NLS:
    labs = [X, Y, X - Y, X - rho*Y][:nl]
    M = list(monos(nl))
    for k in (2, 1, 0):
        for combo in itertools.combinations(M, 4 - k):
            if cost(combo, nl) > CMAX: continue
            if any(min(e[j] for e in combo) > 0 for j in range(nl)): continue   # common root of all terms
            if nl == 4 and all(e[3] == 0 for e in combo): continue
            cs = [1, c1, c2][:4 - k]
            g = expand(sum(c * poly_of(e, labs) for c, e in zip(cs, combo)))
            a = coeffs(g)
            if k == 2: eqs = [m for m in Matrix(cat(a, 4)).T.tolist()] ; C = cat(a, 4)  # 4x3, rank<=2
            if k == 2: eqs = [C.extract([i for i in range(4) if i != r], [0, 1, 2]).det() for r in range(4)]
            if k == 1: C = cat(a, 2); eqs = [C.extract([0, 1], [i, j]).det() for i, j in itertools.combinations(range(5), 2)]
            if k == 0:
                Mt = Matrix([coeffs(poly_of(e, labs)) for e in combo]); eqs = [Mt.extract([0,1,2,3], list(cc)).det() for cc in itertools.combinations(range(6), 4)]
            eqs = [expand(e) for e in eqs if expand(e) != 0]
            vars_ = [v for v in (c1, c2, rho) if any(e.has(v) for e in eqs) or g.has(v)]
            if not eqs: sols = [{}]
            else:
                try: sols = solve(eqs, vars_, dict=True)
                except Exception as ex: print('fail', combo, ex); continue
            for s in sols:
                if any(not v.is_rational for v in s.values()): continue
                if s.get(rho, 2) in (0, 1) or any(s.get(c, 1) == 0 for c in (c1, c2)): continue
                if len(s) < len(vars_): print('  positive-dim', nl, k, combo, s); continue
                found.append((nl, k, combo, s, round(cost(combo, nl), 3))); print('FOUND', found[-1], flush=True)
print('done', len(found))
