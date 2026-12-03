#!/home/user/sage-venv/bin/python
# Rational curves of degree n on the Fermat quintic F: u1^5+u2^5+u3^5+u4^5 = 0 via the 5:1 cyclic cover
# F --> P1 x P1, u |-> (x, y) = (u1/u2, u3/u4).  A rational curve C=(f:g:h:k) (pairwise coprime forms, n <= 4)
# maps birationally to Gamma of bidegree (n, n) and f^5+g^5 = -(h^5+k^5) forces:
#   Gamma meets the lines x = b, y = b (b^5 = -1) ONLY at grid points (b_i, b_j), with
#   A_ij := local intersection with {x=b_i} = local intersection with {y=b_j};  row/col sums of A equal n;
#   A_ij >= 2  ==> Gamma singular at (b_i, b_j).
# Conversely any rational Gamma with these properties lifts (Pic P^1 has no 5-torsion).
# Necessary linear conditions per matrix A; kernel computed over GF(p), p = 1 mod 5.
# Usage: grid.py n p [maxentry]
import sys, itertools
from sage.all import GF, matrix, PolynomialRing, vector, Curve
n, p = int(sys.argv[1]), int(sys.argv[2]); maxe = int(sys.argv[3]) if len(sys.argv) > 3 else n
F = GF(p); B = sorted([b for b in F if b**5 == -1])
assert len(B) == 5
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
def rowcond(x, y):            # value
    return [x**a * y**c for a, c in mons]
def dx(x, y): return [a * x**(a-1) * y**c if a else 0 for a, c in mons]
def dy(x, y): return [c * x**a * y**(c-1) if c else 0 for a, c in mons]
rows_opts = [r for r in itertools.product(range(maxe+1), repeat=5) if sum(r) == n]
mats = []
def dfs(pref, colsum):
    if len(pref) == 5:
        if all(s == n for s in colsum): mats.append(tuple(pref))
        return
    for r in rows_opts:
        cs = [colsum[j] + r[j] for j in range(5)]
        if all(s <= n for s in cs): dfs(pref + [r], cs)
dfs([], [0]*5)
print('n', n, 'p', p, 'matrices', len(mats), flush=True)
R2 = PolynomialRing(F, 'x,y'); X, Y = R2.gens()
stats = {}
hits = []
import numpy as np
# symmetry group of the grid: x -> zeta x, x -> 1/x on each factor, and the swap x <-> y
def perm_of(fun): return tuple(B.index(fun(b)) for b in B)
z5 = [z for z in F if z**5 == 1 and z != 1][0]
G1 = set()
for k in range(5):
    G1.add(perm_of(lambda b, k=k: z5**k * b)); G1.add(perm_of(lambda b, k=k: z5**k / b))
G1 = sorted(G1); assert len(G1) == 10
def canon(A):
    best = None
    for s1 in G1:
        for s2 in G1:
            for T in (A, tuple(zip(*A))):
                M = tuple(tuple(T[s1[i]][s2[j]] for j in range(5)) for i in range(5))
                if best is None or M < best: best = M
    return best
mats = sorted(set(canon(A) for A in mats))
print('orbit representatives', len(mats), flush=True)
def rank_mod_p(M):
    M = np.array(M, dtype=np.int64) % p; r = 0
    for c in range(M.shape[1]):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0: continue
        i = r + nz[0]; M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), p-2, p) % p
        others = np.nonzero(M[:, c])[0]; others = others[others != r]
        M[others] = (M[others] - np.outer(M[others, c], M[r])) % p
        r += 1
        if r == M.shape[0]: break
    return r
for A in mats:
    C = []
    for i in range(5):
        for j in range(5):
            if A[i][j] >= 1: C.append(rowcond(B[i], B[j]))
            if A[i][j] >= 2: C += [dx(B[i], B[j]), dy(B[i], B[j])]
    if rank_mod_p([[int(c) for c in row] for row in C]) == len(mons):
        stats[0] = stats.get(0, 0) + 1; continue
    K = matrix(F, C).right_kernel()
    D = K.dimension(); stats[D] = stats.get(D, 0) + 1
    if D == 0: continue
    for v in (K.basis() if D == 1 else []):
        G = sum(v[m] * X**a * Y**c for m, (a, c) in enumerate(mons))
        if G.degree(X) < n or G.degree(Y) < n: continue
        if any(G(B[i], B[j]) == 0 for i in range(5) for j in range(5) if A[i][j] == 0): continue
        fac = G.factor()
        if len(fac) > 1 or fac[0][1] > 1: continue
        try: gg = Curve(G).genus()
        except Exception as e: gg = 'ERR %s' % e
        if gg == 0 or not isinstance(gg, int) and str(gg).startswith('ERR'): hits.append((A, G, gg))
        stats['genus%s' % gg] = stats.get('genus%s' % gg, 0) + 1
    if D > 1: hits.append((A, 'FAMILY dim %d' % D, None))
print('kernel dims', stats, flush=True)
for A, G, gg in hits: print('HIT', A, G, gg, flush=True)
