"""Plane sections of the Fermat quintic F: sum u_i^5 = 0 with many nodes.
Plane H: sum beta_i u_i = 0, all beta_i != 0.  Singular points of F cap H are the points u_i = eps_i q_i with q_i^4 = beta_i,
eps in mu_4^4 / mu_4, subject to sum eps_i b_i = 0 where b_i = beta_i q_i (b_i^4 = beta_i^5).  They are all ordinary
nodes (the Hessian on the tangent plane has radical <u> exactly when all u_i != 0), so N(b) = #nodes.
This script lists every b in P^3 (no zero coordinate) with N(b) >= NMIN, up to diag(mu_4^4) x S_4, by taking kernels of
all rank-3 triples of eps vectors; it also reports rank-2 pairs/triples whose annihilated line has >= NMIN eps (families).
usage: planes.py [NMIN]"""
import sys, itertools
from sage.all import QQ, I, matrix, vector, QuadraticField
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 5
K = QuadraticField(-1, 'i'); i = K.gen()
mu4 = [K(1), i, K(-1), -i]
E = [vector(K, (1,) + e) for e in itertools.product(mu4, repeat=3)]          # 64 eps, eps_1 = 1

def N(b):
    return [e for e in E if e * b == 0]

def canon(b):
    """canonical rep of b under diag(mu_4^4), S_4 and scaling: normalise each orbit by trying all options"""
    best = None
    for p in itertools.permutations(range(4)):
        c = [b[j] for j in p]
        for s in itertools.product(mu4, repeat=4):
            d = [c[j] * s[j] for j in range(4)]
            d = [x / d[0] for x in d]
            key = tuple((x.list()[0], x.list()[1]) for x in d)
            if best is None or key < best[0]: best = (key, d)
    return best[0]

found = {}
fam = set()
for T in itertools.combinations(range(64), 3):
    M = matrix(K, [E[t] for t in T])
    r = M.rank()
    ker = M.right_kernel().basis()
    if r == 3:
        b = ker[0]
        if any(x == 0 for x in b): continue
        n = len(N(b))
        if n >= NMIN:
            k = canon(b)
            if k not in found: found[k] = (n, b)
    elif r == 2:
        # line of b's: eps annihilating the whole line = eps in span of rows
        ann = [e for e in E if M.stack(matrix(K, [e])).rank() == 2]
        if len(ann) >= NMIN: fam.add(tuple(sorted(E.index(e) for e in ann)))
print('NMIN', NMIN, ' isolated b classes:', len(found), ' rank-2 families:', len(fam))
for k, (n, b) in sorted(found.items(), key=lambda kv: -kv[1][0]):
    b4 = [x**4 / b[0]**4 for x in b]
    rat = all(y in QQ for y in b4)
    print(n, 'b =', list(b), ' b^4 ratios:', b4, ' rational:', rat)
for f in fam: print('family eps idx', f)
