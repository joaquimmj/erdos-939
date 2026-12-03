#!/home/user/sage-venv/bin/python
# Candidate classes of irreducible curves C != line of degree n on the Fermat quintic F, via NS(F) = <75 lines>.
# Necessary conditions for C irreducible, not a line, degree n, arithmetic genus pa:
#   D.H = n,  D.L >= 0 for all 75 lines,  D^2 = 2 pa - 2 - n  (adjunction, K_F = H),  0 <= pa <= (n-1)(n-2)/2.
# Positive definite form 5*Phi(D) = -5 D^2 + 2 (D.H)^2  (NS has signature (1,36), H^2 = 5), so all such D lie in
# the finite set 5*Phi <= 5(2+n) + 2 n^2, enumerated exactly with PARI qfminim.
# Output per candidate: n, pa, D^2, the intersection vector with the 75 lines (3 families x 5 x 5).
# Usage: classes.py n
import sys
from sage.all import load, pari, matrix, ZZ, vector
n = int(sys.argv[1])
M, h, T, bQ, idx = load('ns.sobj')
P = -5*M + 2*matrix(ZZ, h).transpose()*matrix(ZZ, h)
B = 5*(2+n) + 2*n*n
pari.allocatemem(10**9)
r = pari(P).qfminim(B, 10**8)
print('n', n, 'bound', B, 'vectors (up to sign)', r[0], flush=True)
V = matrix(ZZ, r[2]).transpose()     # rows = vectors
hv = V * h
cands = []
for k in range(V.nrows()):
    if abs(hv[k]) != n: continue
    x = V.row(k) * (1 if hv[k] == n else -1)
    w = x * T                        # intersections with the 75 lines
    if min(w) < 0: continue
    s = x * M * x
    pa = (s + 2 + n) // 2
    assert (s + 2 + n) % 2 == 0
    if 0 <= pa <= (n-1)*(n-2)//2: cands.append((pa, s, tuple(w)))
from collections import Counter
print('candidates', len(cands), 'by pa', Counter(c[0] for c in cands), flush=True)
for pa, s, w in sorted(cands):
    A = [[list(w[25*f + 5*i: 25*f + 5*i + 5]) for i in range(5)] for f in range(3)]
    print('CAND pa', pa, 'D2', s, 'fam0', A[0], 'fam1', A[1], 'fam2', A[2])
