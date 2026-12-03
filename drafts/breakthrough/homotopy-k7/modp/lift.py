"""Exact analysis over Q of one general configuration (ex, st, d, pat) (line number argv[2] of file argv[1], 0-based):
ideal of the coefficients of sum l_i t^a_i prod (t - rho_x)^e, first dimG labels fixed to 1, -1, 2, l_1 = 1, saturated by
nonzero pairwise distinct roots and l2 l3 l4. Prints dimension, degree and, if 0-dimensional, the minimal polynomial of a
random linear form (its factorisation over Q gives the fields of definition of the solutions)."""
import sys, ast
from sage.all import QQ, PolynomialRing
ex, st, d, pat = ast.literal_eval(open(sys.argv[1]).readlines()[int(sys.argv[2])])
L = 1 + max(x for t in st for x in t)
A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]; dimG = 1 + (max(A) == 0) + (max(B) == 0)
names = ['r%d' % x for x in range(dimG, L)] + ['l2', 'l3', 'l4', 'w']
P = PolynomialRing(QQ, names, order='degrevlex'); G = P.gens()
rts = [P(v) for v in [1, -1, 2][:dimG]] + list(G[:L - dimG]); lam = [P(1)] + list(G[L - dimG:L - dimG + 3]); w = G[-1]
tt = PolynomialRing(P, 't').gen()
F = sum(lam[i] * tt**pat[i][0] * P.prod(1 for _ in []) * __import__('functools').reduce(lambda u, v: u*v, [(tt - rts[x])**e for x, e in zip(st[i], pat[i][1])], tt**0) for i in range(4))
sat = lam[1]*lam[2]*lam[3]
for i in range(L):
    sat *= rts[i]
    for j in range(i): sat *= rts[i] - rts[j]
I = P.ideal([c for c in F.list() if c != 0] + [1 - w*sat])
gb = I.groebner_basis('libsingular:slimgb')
print('config', (ex, st, d, pat)); print('dim', I.dimension())
if I.dimension() == 0:
    print('vector space dim (number of solutions with multiplicity)', I.vector_space_dimension())
    for v in G[:L - dimG + 3]:
        E = I.elimination_ideal([g for g in G if g != v])
        print(v, [(f, m) for f, m in E.gens()[0].univariate_polynomial().factor()])
