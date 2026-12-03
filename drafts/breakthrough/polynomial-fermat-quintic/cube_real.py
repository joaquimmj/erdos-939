# Cube configuration of the unique conic identity: check that no anti-holomorphic symmetry
# fixing every diagonal has fixed points  ==> no Mobius image with all four quadratics real.
from sage.all import *
K = CyclotomicField(3); w = K.gen()
pts = [Infinity, K(0), K(1), w, w**2, K(-2), -2*w, -2*w**2]
pairs = [(0,1), (2,5), (3,6), (4,7)]
def mob(M, x):
    a,b,c,d = M.list()
    if x == Infinity: return Infinity if c == 0 else a/c
    den = c*x + d
    return Infinity if den == 0 else (a*x+b)/den
def through(x):  # Mobius sending 0,1,inf -> x0,x1,xinf  (finite case handled generally)
    pass
P1 = ProjectiveSpace(K, 1)
def hom(x): return P1(1,0) if x == Infinity else P1(x,1)
src = [hom(pts[1]), hom(pts[2]), hom(pts[0])]
idx = {hom(p): i for i, p in enumerate(pts)}
syms = []
import itertools
for tr in itertools.permutations(range(8), 3):
    tgt = [hom(pts[i]) for i in tr]
    # Mobius sending 0->tgt0, 1->tgt1, inf->tgt2: columns v0 = lam*tgt0, v_inf = mu*tgt2 with lam*tgt0+mu*tgt2 ~ tgt1
    A = matrix(K, [[tgt[0][0], tgt[2][0]], [tgt[0][1], tgt[2][1]]])
    if A.det() == 0: continue
    lm = A.solve_right(vector(K, [tgt[1][0], tgt[1][1]]))
    M = matrix(K, [[lm[1]*tgt[2][0], lm[0]*tgt[0][0]], [lm[1]*tgt[2][1], lm[0]*tgt[0][1]]])
    # columns: image of inf (e1) and image of 0 (e2) in coords (x:y), x/y; M*(x,y)
    def app(p): v = M*vector(K, list(p)); return P1(v[0], v[1])
    img = [app(hom(p)) for p in pts]
    if all(q in idx for q in img):
        syms.append([idx[q] for q in img])
print('Mobius stabiliser size:', len(syms))
# anti-holomorphic maps g = h o conj ; conj permutes pts
cj = [idx[hom(p if p == Infinity else p.conjugate())] for p in pts]
good = []
for h in syms:
    g = [h[cj[i]] for i in range(8)]
    if all(set((g[a], g[b])) == set((a, b)) for a, b in pairs):
        good.append(g)
print('anti-holomorphic symmetries fixing every diagonal (as permutations of the 8 points):', good)
print('each one moves every point (no fixed point among vertices):', [all(g[i] != i for i in range(8)) for g in good])
