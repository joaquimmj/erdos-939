#!/home/user/sage-venv/bin/python
# Classes of curves that can come from a curve DEFINED OVER Q on some diagonal quintic S(a) (see galois.py): they are
# fixed by Gal(Q(zeta10)/Q) acting on NS(F) through its action on the 75 lines.  Enumerate, in the invariant
# sublattice, all D with D.H = n, D.L >= 0 for all lines, D^2 = 2pa - 2 - n, 0 <= pa <= (n-1)(n-2)/2.
# Usage: galois_classes.py nmax
import sys
from sage.all import load, matrix, ZZ, QQ, pari, block_matrix, identity_matrix
nmax = int(sys.argv[1])
M, h, T, bQ, idx = load('ns.sobj')
X = (M.change_ring(QQ).inverse() * T.change_ring(QQ)).change_ring(ZZ)      # 37 x 75 line coordinates
lines = [(P, i, j) for P in range(3) for i in range(5) for j in range(5)]
def kmap(m, k): return ((m*(2*k+1)) % 10 - 1)//2
pi = [lines.index((P, kmap(3, i), kmap(3, j))) for (P, i, j) in lines]
Xp = matrix(ZZ, [[X[r, pi[s]] for s in range(75)] for r in range(37)])
Pm = Xp.change_ring(QQ) * X.change_ring(QQ).pseudoinverse() if False else (X.change_ring(QQ).solve_left(Xp.change_ring(QQ)) if False else None)
# Pm with Pm * X = Xp (action on coordinates); solve via a basis of 37 independent lines
cols = X.change_ring(QQ).pivots()
Xb = X.matrix_from_columns(cols).change_ring(QQ); Xpb = Xp.matrix_from_columns(cols).change_ring(QQ)
Pm = Xpb * Xb.inverse()
assert Pm * X.change_ring(QQ) == Xp.change_ring(QQ) and Pm.denominator() == 1
Pm = Pm.change_ring(ZZ)
assert Pm.transpose() * M * Pm == M
Inv = (Pm - identity_matrix(ZZ, 37)).right_kernel_matrix()     # rows: Z-basis of invariant sublattice (saturated)
r = Inv.nrows(); print('rank of Galois-invariant sublattice:', r)
Mi = Inv * M * Inv.transpose(); hi = Inv * h
print('Gram:', Mi.list(), ' h:', list(hi))
Ti = Inv * T
P = -5*Mi + 2*matrix(ZZ, hi).transpose() * matrix(ZZ, hi)
assert P.is_positive_definite()
import re
from collections import Counter
from sage.all import vector
conics = [vector(ZZ, [int(a) for a in re.findall(r'-?\d+', l.split(' x ')[1])]) for l in open('classes_n2.txt') if l.startswith('CAND')]
assert len(conics) == 125
MC = M * matrix(ZZ, conics).transpose()          # D.Q = xfull * MC
# further exact irreducible curves: the 90 exact elliptic quartics (ellclass.py) and irreducible plane quartics in |H - L|
# (75 classes), given by intersection vectors w; D.c from w via the line coordinates: c = X^+ ... use T: w = xc * T
import pickle, os
extra = []
if os.path.exists('exact_elliptic_classes.pkl'):
    Tq = T.change_ring(QQ); piv = Tq.pivots()
    Tb = Tq.matrix_from_columns(piv)
    for wv in pickle.load(open('exact_elliptic_classes.pkl', 'rb')):
        xc = Tb.solve_left(vector(QQ, [wv[k] for k in piv])); assert xc * Tq == vector(QQ, wv); extra.append(xc)
    Hx = Tb.solve_left(vector(QQ, [h[k] for k in range(37)])) if False else None
Xq = (M.change_ring(QQ).inverse() * T.change_ring(QQ))
hx = M.change_ring(QQ).inverse() * vector(QQ, h)       # coordinates of H
for s_ in range(75): extra.append(hx - Xq.column(s_))   # H - L
ME = M.change_ring(QQ) * matrix(QQ, extra).transpose()
print('extra exact curve classes:', len(extra))
for n in range(1, nmax + 1):
    B = 5*(2+n) + 2*n*n
    res = pari(P).qfminim(B, 10**6)
    V = matrix(ZZ, res[2]).transpose() if res[0] > 0 else matrix(ZZ, 0, r)
    out = []
    for v in V.rows():
        for sgn in (1, -1):
            x = sgn*v
            if x * hi != n: continue
            w = x * Ti
            if min(w) < 0: continue
            s = x * Mi * x
            if (s + 2 + n) % 2: continue
            pa = (s + 2 + n)//2
            if not (0 <= pa <= (n-1)*(n-2)//2): continue
            xf = x * Inv
            dq = xf * MC
            isconic = (n == 2 and min(dq) < 0)   # D = Q itself has D.Q = -4
            de = xf * ME
            tag = 'negQ' if (min(dq) < 0 and not isconic) else ('negE' if (n != 4 and min(de) < 0) else 'ok')
            out.append((pa, s, tag, tuple(w)))
    print('n', n, 'vectors', res[0], 'Galois-fixed candidates (pa, D2, conic test):', sorted(Counter((pa, s, t) for pa, s, t, w in out).items()), flush=True)
    for pa, s, t, w in sorted(out):
        if t == 'ok' and pa <= 1: print('   SURVIVOR pa', pa, 'D2', s, 'w', w, flush=True)
