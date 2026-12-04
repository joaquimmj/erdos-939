#!/home/user/sage-venv/bin/python
# Exhaustive mod-p scan of |2H - L - L'| on the Fermat quintic (L: u0+u1=u2+u3=0, L': u0+u2=u1+u3=0; rational lines):
# all members over F_p (P^4(F_p)); residual octic C, Hilbert polynomial (expect 8t-8), singular-scheme length l.
# Flagged (l >= LMIN or wrong HP) members are decomposed over F_p; F_p-irreducible ones get a smooth-point test
# (absolute irreducibility) and Singular's genus.  Usage: scan2hll.py p LMIN [start stop]
import sys, itertools, time
from sage.all import GF, PolynomialRing, matrix, ProjectiveSpace, singular
p = int(sys.argv[1]); LMIN = int(sys.argv[2]); K = GF(p)
R = PolynomialRing(K, 'u0,u1,u2,u3'); U = R.gens(); F = sum(u**5 for u in U)
IL = R.ideal([U[0]+U[1], U[2]+U[3]]).intersection(R.ideal([U[0]+U[2], U[1]+U[3]]))
mons = [R.monomial(*a) for a in itertools.product(range(3), repeat=4) if sum(a) == 2]
cands = [g*m for g in IL.gens() if g.degree() == 1 for m in U] + [g for g in IL.gens() if g.degree() == 2]
B = matrix(K, [[q.monomial_coefficient(m) for m in mons] for q in cands]).row_space().basis()
V = [sum(c*m for c, m in zip(b, mons)) for b in B]; assert len(V) == 5
pts = list(ProjectiveSpace(K, 4).rational_points())
a, b = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, len(pts))
singular.lib('normal.lib')
def smooth_pt(I, Sg):
    for al in list(K) + [None]:
        H = U[3] if al is None else U[0] - al*U[3]
        Z = (I + R.ideal([H])).saturation(R.ideal(U))[0]
        if Z.dimension() != 1: continue
        for P in Z.minimal_associated_primes():
            if P.hilbert_polynomial() != 1: continue
            M = matrix(K, [[g.monomial_coefficient(u) for u in U] for g in P.gens() if g.degree() == 1])
            q = list(M.right_kernel().basis()[0])
            if not all(g(*q) == 0 for g in Sg.gens()): return q
    return None
hist = {}; t0 = time.time()
for idx in range(a, min(b, len(pts))):
    c = pts[idx]; G = sum(ci*v for ci, v in zip(c, V))
    I = R.ideal([G, F]).quotient(IL); hp = I.hilbert_polynomial()
    okhp = [int(x) for x in hp.list()] == [-8, 8]
    if okhp:
        Jm = matrix(R, [[g.derivative(x) for x in U] for g in I.gens()])
        S = (I + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        l = S.hilbert_polynomial(); l = int(l) if l.degree() <= 0 else 999
    else: l = -1
    hist[l] = hist.get(l, 0) + 1
    if okhp and l < LMIN: continue
    out = 'FLAG idx %d c %s HP %s l %s G = %s ::' % (idx, tuple(c), hp, l, G.factor())
    for P in I.primary_decomposition():
        Pr = P.radical()
        if Pr.dimension() != 2: continue
        Jm = matrix(R, [[g.derivative(x) for x in U] for g in Pr.gens()])
        Sg = (Pr + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        sl = Sg.hilbert_polynomial()
        if sl == 0: out += ' [comp HP %s smooth]' % P.hilbert_polynomial(); continue
        pt = smooth_pt(Pr, Sg)
        g = singular.genus(singular(Pr)) if pt else 'n/a'
        out += ' [comp HP %s red %s sing %s absirr %s genus %s]' % (P.hilbert_polynomial(), P == Pr, sl, bool(pt), g)
    print(out, flush=True)
print('histogram of l (-1 = HP != 8t-8):', sorted(hist.items()), 'time %.0fs' % (time.time() - t0), flush=True)
