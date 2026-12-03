#!/home/user/sage-venv/bin/python
# Same as classes.py, but streams the vectors with PARI forqfvec (no storage): candidates for classes D of irreducible
# curves of degree n, arithmetic genus pa (0 <= pa <= (n-1)(n-2)/2), not lines, on the Fermat quintic.
# Conditions: D.H = n, D.L >= 0 for the 75 lines, D^2 = 2pa - 2 - n; enumerated inside 5Phi(D) = -5D^2 + 2(D.H)^2 <= B.
# Usage: classes2.py n [pamax]
import sys
from sage.all import load, pari, matrix, ZZ
n = int(sys.argv[1])
pamax = int(sys.argv[2]) if len(sys.argv) > 2 else (n-1)*(n-2)//2
M, h, T, bQ, idx = load('ns.sobj')
P = -5*M + 2*matrix(ZZ, h).transpose()*matrix(ZZ, h)
B = -5*(-2-n) + 2*n*n      # pa = 0 is the largest 5Phi
pari.allocatemem(5*10**8)
pari('P = %s; Mg = %s; hh = %s; TT = %s; nn = %d; pamax = %d; C = List(); cnt = 0;' %
     (pari(P), pari(M), pari(matrix(ZZ, h)), pari(T.transpose()), n, pamax))
pari('''forqfvec(v, P, %d, cnt++; my(d = (hh*v)[1]); if(abs(d) == nn, my(x = if(d > 0, v, -v), w = TT*x);
        if(vecmin(w) >= 0, my(s = (x~*Mg*x)); my(pa = (s + 2 + nn)/2); if(pa >= 0 && pa <= pamax, listput(C, [pa, s, w~])))))''' % B)
C = pari('C'); print('n', n, 'bound', B, 'vectors (up to sign)', pari('cnt'), 'candidates', len(C), flush=True)
from collections import Counter
print('by pa', Counter(int(c[0]) for c in C))
for c in sorted(C, key=lambda c: (int(c[0]), [int(a) for a in c[2]])):
    w = [int(a) for a in c[2]]
    A = [[w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)] for f in range(3)]
    print('CAND pa', c[0], 'D2', c[1], 'fam0', A[0], 'fam1', A[1], 'fam2', A[2])
