"""Post-processing of two_point.py: for every solution (P1, P2) (one representative per prime component over GF(p)),
compute the conic(s) with contact >= 4 at P1, >= 3 at P2, whether it is smooth, and its full intersection multiset
with X (multiplicities over the algebraic closure). usage: two_point_post.py p"""
import sys, pickle, collections
from sage.all import GF, PolynomialRing, matrix, factorial
p = int(sys.argv[1])
R = PolynomialRing(GF(p), 'x1,y1,i1,x2,y2,i2', order='degrevlex')
gb = [R(s) for s in pickle.load(open(f'/home/user/erdos-939/drafts/breakthrough/five-term-reduction/two_point_gb_{p}.pkl', 'rb'))]
I = R.ideal(gb)
S = PolynomialRing(GF(p), 'x,y,i'); x, y, i = S.gens()
def D(g): return g.derivative(x) + g.derivative(y) * (-x**4 * i**4) + g.derivative(i) * (x**4 * i**6)
rowsP = []; cur = [x**2, x*y, y**2, x, y, S(1)]
for n in range(6):
    rowsP.append([c / factorial(n) for c in cur]); cur = [D(c) for c in cur]
stats = collections.Counter()
for P in I.minimal_associated_primes():
    n = P.vector_space_dimension()
    Fq = GF(p**n, 'a') if n > 1 else GF(p)
    pts = P.variety(ring=Fq)
    pt = pts[0]
    v = [pt[R.gen(j)] for j in range(6)]
    def ev(r, a, b, c): return [Fq(e(a, b, c)) for e in r]
    M = matrix(Fq, [ev(r, v[0], v[1], v[2]) for r in rowsP[:4]] + [ev(r, v[3], v[4], v[5]) for r in rowsP[:3]])
    ker = M.right_kernel().basis()
    T = PolynomialRing(Fq, 'U,V'); U, V = T.gens()
    for c in ker:
        A = matrix(Fq, [[c[0], c[1]/2, c[3]/2], [c[1]/2, c[2], c[4]/2], [c[3]/2, c[4]/2, c[5]]])
        smooth = A.det() != 0
        if not smooth:
            key = ('singular conic',); stats[key] += 1; print(n, len(ker), key, flush=True); continue
        P1 = [v[0], v[1], Fq(1)]
        q = lambda w: sum(w[a] * (A * matrix(Fq, 3, 1, w))[a, 0] for a in range(3))
        w = [U, V, T(0)]
        qw = sum(w[a] * sum(A[a, b] * w[b] for b in range(3)) for a in range(3))
        grad = sum(2 * sum(A[a, b] * P1[b] for b in range(3)) * w[a] for a in range(3))
        Spt = [qw * P1[a] - grad * w[a] for a in range(3)]
        Fx = sum(sp**5 for sp in Spt)
        fac = Fx.factor()
        pat = tuple(sorted([e for f, e in fac for _ in range(f.degree())], reverse=True))
        key = ('smooth', pat, Fx.degree()); stats[key] += 1
        print(n, len(ker), key, flush=True)
print('SUMMARY')
for k_, c_ in sorted(stats.items(), key=str): print(k_, c_)
