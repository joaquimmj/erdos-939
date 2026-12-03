"""Pairs P1 != P2 on X: x^5 + y^5 + 1 = 0 (chart z = 1, y != 0) such that some conic has contact >= 4 at P1 and >= 3
at P2:  rank [M_4(P1); M_3(P2)] <= 5  (all seven 6x6 minors vanish).  Necessary condition for every conic pattern
(1,4,5), (2,3,5), (2,4,4), (3,3,4), (5,5).  usage: two_point.py p   (p = 0: over Q)"""
import sys, itertools
from sage.all import QQ, GF, PolynomialRing, matrix, factorial
p = int(sys.argv[1]); F = QQ if p == 0 else GF(p)
R = PolynomialRing(F, 'x1,y1,i1,x2,y2,i2', order='degrevlex'); x1, y1, i1, x2, y2, i2 = R.gens()
J = R.ideal([x1**5 + y1**5 + 1, y1 * i1 - 1, x2**5 + y2**5 + 1, y2 * i2 - 1])
def D(g, x, y, i): return J.reduce(g.derivative(x) + g.derivative(y) * (-x**4 * i**4) + g.derivative(i) * (x**4 * i**6))
def rows(x, y, i, m):
    mons = [x**2, x*y, y**2, x, y, R(1)]; out = []; cur = list(mons)
    for n in range(m):
        out.append([c / factorial(n) for c in cur]); cur = [D(c, x, y, i) for c in cur]
    return out
M = matrix(R, rows(x1, y1, i1, 4) + rows(x2, y2, i2, 3))
minors = [J.reduce(m) for m in M.minors(6)]
I = R.ideal(minors) + J
I = I.saturation(R.ideal([x1 - x2, y1 - y2]))[0]
print('dim', I.dimension(), flush=True)
print('vdim', I.vector_space_dimension(), flush=True)
import pickle
pickle.dump([str(g) for g in I.groebner_basis()], open(f'/home/user/erdos-939/drafts/breakthrough/five-term-reduction/two_point_gb_{p}.pkl', 'wb'))
for P in I.minimal_associated_primes():
    print('PRIME vdim', P.vector_space_dimension(), [str(g)[:120] for g in P.gens()], flush=True)
