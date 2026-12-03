#!/home/user/sage-venv/bin/python
# Sliced version of classes2.py (only D.H = n is enumerated): D = n L0 + y, y in N = H^perp (rank 36), coordinates
# z = (y, k) in Z^37 with the positive definite integral form Q'(z) = -5 D_k^2 + k^2 (n^2 + 1), D_k = k n L0 + y,
# (-5 D^2 + (D.H)^2 = -5 (D - (D.H) H/5)^2 >= 0 by Hodge index).  For k = 1: Q' = -5 D^2 + n^2 + 1, and
# D^2 = 2 pa - 2 - n >= -2 - n gives Q' <= 5 (2 + n) + n^2 + 1.  Filter k = +-1, D.L >= 0, 0 <= pa <= pamax.
# Usage: classes3.py n [pamax]
import sys
from sage.all import load, pari, matrix, ZZ, QQ, block_matrix
n = int(sys.argv[1])
pamax = int(sys.argv[2]) if len(sys.argv) > 2 else (n-1)*(n-2)//2
M, h, T, bQ, idx = load('ns.sobj')
X = M.change_ring(QQ).inverse() * T.change_ring(QQ)           # columns: coordinates of the 75 lines
assert X.denominator() == 1; X = X.change_ring(ZZ)
L0 = X.column(0); assert L0 * h == 1
Nb = matrix(ZZ, h).right_kernel_matrix().transpose()          # 37 x 36, basis of H^perp
Bm = block_matrix([[Nb, matrix(ZZ, n*L0).transpose()]])        # z -> D
Qp = -5 * Bm.transpose() * M * Bm
Qp[36, 36] += n*n + 1 + 0                                      # add k^2 (n^2 + 1)
assert Qp.is_positive_definite()
Bd = 5*(2+n) + n*n + 1
pari.allocatemem(5*10**8)
pari('Q = %s; Bm = %s; Mg = %s; Lt = %s; nn = %d; pamax = %d; C = List(); cnt = 0;' %
     (pari(Qp), pari(Bm), pari(M), pari(T.transpose()), n, pamax))
pari('''forqfvec(v, Q, %d, cnt++; if(abs(v[37]) == 1, my(x = Bm*(v*v[37]), w = Lt*x);
        if(vecmin(w) >= 0, my(s = x~*Mg*x, pa = (s + 2 + nn)/2); if(pa >= 0 && pa <= pamax, listput(C, [pa, s, w~, x~])))))''' % Bd)
C = pari('C'); print('n', n, 'bound', Bd, 'vectors (up to sign)', pari('cnt'), 'candidates', len(C), flush=True)
from collections import Counter
print('by pa', Counter(int(c[0]) for c in C))
for c in sorted(C, key=lambda c: (int(c[0]), [int(a) for a in c[2]])):
    w = [int(a) for a in c[2]]
    A = [[w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)] for f in range(3)]
    print('CAND pa', c[0], 'D2', c[1], 'fam0', A[0], 'fam1', A[1], 'fam2', A[2], 'x', [int(a) for a in c[3]])
