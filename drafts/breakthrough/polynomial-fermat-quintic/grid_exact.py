#!/home/user/sage-venv/bin/python
# Exact (characteristic 0) version of grid.py.  Rational curves of degree n <= 4 on the Fermat quintic
# u1^5+u2^5+u3^5+u4^5 = 0  <->  rational Gamma in P1xP1 of bidegree (n,n) through the 5x5 grid {(b_i,b_j): b^5=-1}
# with the incidence matrix A (see grid.py).  For every orbit representative A:
#   1. rank of the linear conditions mod p (p = 1 mod 10): full rank mod p => full rank over Q(zeta10)  (rigorous);
#   2. otherwise exact kernel over K = Q(zeta10); each member of dimension-1 kernels is examined over K
#      (bidegree, forbidden grid points, absolute irreducibility via factorisation over K and mod p, geometric genus).
#   Kernels of dimension >= 2 are printed for separate treatment (pencil_exact.py).
# Usage: grid_exact.py n [p]
import sys, itertools
import numpy as np
from sage.all import CyclotomicField, GF, matrix, PolynomialRing, Curve, QQ
n = int(sys.argv[1]); p = int(sys.argv[2]) if len(sys.argv) > 2 else 31
K = CyclotomicField(10); z = K.gen()
B = [z**(2*k+1) for k in range(5)]                    # roots of x^5+1, ordered by k
assert all(b**5 == -1 for b in B)
Fp = GF(p); zp = [x for x in Fp if x != 0 and x.multiplicative_order() == 10][0]
Bp = [zp**(2*k+1) for k in range(5)]                  # one ring hom Z[zeta10] -> F_p, z -> zp
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
def falling(a, k):
    r = 1
    for i in range(k): r *= a - i
    return r
def conds(Bl, A):
    C = []
    for i in range(5):
        for j in range(5):
            x, y = Bl[i], Bl[j]
            if A[i][j] >= 1: C.append([x**a * y**c for a, c in mons])
            # local intersection A_ij with x=b_i (resp. y=b_j): d^k/dy^k G(b_i,.) and d^k/dx^k G(.,b_j) vanish, k < A_ij
            for k in range(1, A[i][j]):
                C.append([falling(a, k) * x**(a-k) * y**c if a >= k else 0 for a, c in mons])
                C.append([falling(c, k) * x**a * y**(c-k) if c >= k else 0 for a, c in mons])
    return C
# enumerate matrices with row/col sums n, canonicalise under the symmetry group (as in grid.py)
rows_opts = [r for r in itertools.product(range(n+1), repeat=5) if sum(r) == n]
mats = []
def dfs(pref, colsum):
    if len(pref) == 5:
        if all(s == n for s in colsum): mats.append(tuple(pref))
        return
    for r in rows_opts:
        cs = [colsum[j] + r[j] for j in range(5)]
        if all(s <= n for s in cs): dfs(pref + [r], cs)
dfs([], [0]*5)
def perm_of(fun): return tuple(B.index(fun(b)) for b in B)
z5 = z**2
G1 = sorted(set([perm_of(lambda b, k=k: z5**k * b) for k in range(5)] + [perm_of(lambda b, k=k: z5**k / b) for k in range(5)]))
assert len(G1) == 10
def canon(A):
    best = None
    for s1 in G1:
        for s2 in G1:
            for T in (A, tuple(zip(*A))):
                M = tuple(tuple(T[s1[i]][s2[j]] for j in range(5)) for i in range(5))
                if best is None or M < best: best = M
    return best
reps = sorted(set(canon(A) for A in mats))
print('n', n, 'matrices', len(mats), 'orbit reps', len(reps), flush=True)
R2 = PolynomialRing(K, 'x,y'); X, Y = R2.gens()
Rp = PolynomialRing(Fp, 'x,y'); Xp, Yp = Rp.gens()
stats = {}
for A in reps:
    Cp = matrix(Fp, conds(Bp, A))
    if Cp.rank() == len(mons): stats['fullrank_modp'] = stats.get('fullrank_modp', 0) + 1; continue
    Ker = matrix(K, conds(B, A)).right_kernel()
    D = Ker.dimension(); stats['dim%d' % D] = stats.get('dim%d' % D, 0) + 1
    if D == 0: continue
    if D >= 2: print('FAMILY', D, A, flush=True); continue
    v = Ker.basis()[0]
    G = sum(v[m] * X**a * Y**c for m, (a, c) in enumerate(mons))
    if G.degree(X) < n or G.degree(Y) < n: stats['lowdeg'] = stats.get('lowdeg', 0) + 1; continue
    if any(G(B[i], B[j]) == 0 for i in range(5) for j in range(5) if A[i][j] == 0):
        stats['forbidden'] = stats.get('forbidden', 0) + 1; continue
    # Reduce mod the prime (zeta10 -> zp).  If the reduction is absolutely irreducible (checked over GF(p^k), k <= n,
    # enough since conjugate components would have bidegree (n/k, n/k)) and of geometric genus >= 1, G is not rational:
    # the normalisation P^1 of a rational G extends over the prime and maps onto the reduced curve.
    try:
        Gp = Rp(sum(Fp(v[m].polynomial().change_ring(Fp)(zp)) * Xp**a * Yp**c for m, (a, c) in enumerate(mons)))
        absirr = Gp.degree(Xp) == n and Gp.degree(Yp) == n and all(len(f) == 1 and f[0][1] == 1 for f in
                  [Gp.change_ring(GF(p**k, 'w')).factor() for k in range(1, n+1)])
    except ZeroDivisionError:
        absirr = False   # p in a denominator: use the exact path below
    if absirr:
        gp = Curve(Gp).genus()
        if gp >= 1: stats['genus%s_modp' % gp] = stats.get('genus%s_modp' % gp, 0) + 1; continue
    fac = G.factor()
    if len(fac) > 1 or fac[0][1] > 1:
        stats['reducibleK'] = stats.get('reducibleK', 0) + 1; print('REDUCIBLE over K', A, [(f.degrees(), e) for f, e in fac]); continue
    g = Curve(G).genus()
    stats['genus%s' % g] = stats.get('genus%s' % g, 0) + 1
    if g == 0: print('GENUS0', A, G, flush=True)
print('stats', stats, flush=True)
