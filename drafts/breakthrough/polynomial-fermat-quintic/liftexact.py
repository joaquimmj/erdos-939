#!/home/user/sage-venv/bin/python
# Exact over K = Q(zeta10): for the k-th orbit representative (pa = 1 classes), unique kernel G of the grid system
# (projection f with 1-dim kernel), ideal (F, G_hom) saturated by the base lines, minimal associated primes over K.
# Prints components (dimension, Hilbert polynomial, generators) and checks that each degree-4 component lies on F.
# Usage: liftexact.py repsfile k
import sys, re
from sage.all import CyclotomicField, matrix, PolynomialRing, save
n = 4; k0 = int(sys.argv[2])
K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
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
pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
S = PolynomialRing(K, 'u0,u1,u2,u3', order='degrevlex'); U = S.gens()
Fe = sum(u**5 for u in U)
L = [l for l in open(sys.argv[1]) if l.startswith('CAND pa 1')][k0]
w = [int(a) for a in re.findall(r'-?\d+', L.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' '))]
for f in range(3):
    A = [w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)]
    Ker = matrix(K, conds(A)).right_kernel()
    if Ker.dimension() == 1: break
print('fam', f, 'A', A, flush=True)
v = Ker.basis()[0]; (a, b), (c, d) = pairs[f]
Gh = sum(v[m] * U[a]**e1 * U[b]**(n-e1) * U[c]**e2 * U[d]**(n-e2) for m, (e1, e2) in enumerate(mons))
I = S.ideal([Fe, Gh])
I = I.saturation(S.ideal([U[a], U[b]]))[0].saturation(S.ideal([U[c], U[d]]))[0]
print('saturated', flush=True)
P = I.minimal_associated_primes()
out = []
for Q in P:
    hp = Q.hilbert_polynomial(); print('component', Q.dimension(), hp, flush=True)
    if hp.degree() == 1 and hp.leading_coefficient() == 4:
        Gs = Q.groebner_basis(); quad = [g for g in Gs if g.degree() == 2]
        print('   quadrics:', quad, flush=True); print('   F in Q:', Fe in Q, flush=True)
        out.append(list(Gs))
save(out, 'elliptic_quartics_rep%d' % k0)
