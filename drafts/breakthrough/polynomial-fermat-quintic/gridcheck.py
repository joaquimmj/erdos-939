#!/home/user/sage-venv/bin/python
# For candidate classes (classes3.py output, degree n): for each of the 3 projections F -> P1xP1 the image Gamma of an
# irreducible degree-n curve (n <= 4: it misses the base points, see NOTES) has bidegree (n,n) and
# G(b_i, y) = c prod_j (y - b_j)^{A_ij}, G(x, b_j) = c' prod_i (x - b_i)^{A_ij}, A = intersection matrix with that
# family of 25 lines.  Linear conditions on G; full rank mod p (p = 1 mod 10, zeta10 -> zp) => full rank over
# Q(zeta10) => no such curve.  Prints, per candidate, the kernel dimensions mod p of the 3 families.
# Family P uses x = u_a/u_b, y = u_c/u_d exactly as in lines.py, b_k = zeta10^(2k+1) -> zp^(2k+1).
import sys, re
from sage.all import GF, matrix
n = int(sys.argv[2]); p = int(sys.argv[3]) if len(sys.argv) > 3 else 31
Fp = GF(p); zp = [a for a in Fp if a != 0 and a.multiplicative_order() == 10][0]
B = [zp**(2*k+1) for k in range(5)]
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
def falling(a, k):
    r = 1
    for i in range(k): r *= a - i
    return r
def conds(A):
    C = []
    for i in range(5):
        for j in range(5):
            x, y = B[i], B[j]
            if A[i][j] >= 1: C.append([x**a * y**c for a, c in mons])
            for k in range(1, A[i][j]):
                C.append([falling(a, k) * x**(a-k) * y**c if a >= k else 0 for a, c in mons])
                C.append([falling(c, k) * x**a * y**(c-k) if c >= k else 0 for a, c in mons])
    return C
from collections import Counter
stat = Counter(); survivors = []
for l in open(sys.argv[1]):
    if not l.startswith('CAND'): continue
    pa = int(l.split()[2])
    w = [int(a) for a in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' '))]
    dims = []
    for f in range(3):
        A = [w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)]
        dims.append(len(mons) - matrix(Fp, conds(A)).rank())
    stat[(pa, tuple(sorted(dims)))] += 1
    if min(dims) > 0: survivors.append(l.strip())
print(dict(stat))
print('survivors (all 3 kernels nonzero):', len(survivors))
for s in survivors[:5]: print(s[:400])
