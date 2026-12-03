"""V4-symmetric (2,2,2,2)-orbifold identities.  Branch points 0,1,lam,oo of E: y^2=x(x-1)(x-lam); the 2-torsion
translations act on the x-line as the Klein group V4 = {id, g1, g2, g3} of Moebius maps permuting {0,1,lam,oo}.
Base binary form h = X^A0 (X-Z)^A1 (X-lam Z)^AL Z^AI prod_i (X - a_i Z)^m_i, A* in {0} u [3,..], m_i >= 5.
Seek c1,c2,c3 with h + c1 h∘g1 + c2 h∘g2 + c3 h∘g3 = 0 (four terms, each 5-powerful at non-branch roots and
'powerful^3' at branch roots: the (2,2,2,2) profile).  Gröbner over GF(p) (two primes) in (lam, a_i, c_j), saturated.
usage: v4orbit.py R NMAX   (R = number of extra roots, 0..2)"""
import sys, itertools, time
from sage.all import GF, QQ, PolynomialRing
R = int(sys.argv[1]); NMAX = int(sys.argv[2])
def run(k, pat):
    A0, A1, AL, AI, ms = pat
    names = ['lam'] + ['a%d' % i for i in range(R)] + ['c1', 'c2', 'c3', 'w']
    P = PolynomialRing(k, names, order='degrevlex'); G = P.gens()
    lam, a, c, w = G[0], G[1:1+R], G[1+R:4+R], G[4+R]
    S = PolynomialRing(P, ['X', 'Z']); X, Z = S.gens()
    def h(X, Z):
        f = X**A0 * (X - Z)**A1 * (X - lam*Z)**AL * Z**AI
        for ai, mi in zip(a, ms): f *= (X - ai*Z)**mi
        return f
    F = h(X, Z) + c[0]*h(lam*Z, X) + c[1]*h(X - lam*Z, X - Z) + c[2]*h(lam*X - lam*Z, X - lam*Z)
    s = lam*(lam - 1)*c[0]*c[1]*c[2]
    for i, ai in enumerate(a):
        s *= ai*(ai - 1)*(ai - lam)
        for j in range(i): s *= ai - a[j]
    I = P.ideal([cf for cf in F.coefficients()] + [1 - w*s])
    return I
def nonempty(I):
    gb = I.groebner_basis('libsingular:slimgb')
    return not any(g.is_constant() and g != 0 for g in gb)
F1, F2 = GF(536870909), GF(536870879)
n = cand = 0; t0 = time.time()
seen = set()
for A in itertools.product([0, 3, 4, 5, 6], repeat=4):
    for ms in itertools.product(range(5, 9), repeat=R):
        if list(ms) != sorted(ms): continue
        N = sum(A) + sum(ms)
        if N > NMAX or N == 0: continue
        # V4 acts on (A0,A1,AL,AI) by double transpositions: canonical rep
        orb = [A, (A[3], A[2], A[1], A[0]), (A[2], A[3], A[0], A[1]), (A[1], A[0], A[3], A[2])]
        key = (min(orb), ms)
        if key in seen: continue
        seen.add(key)
        pat = (A[0], A[1], A[2], A[3], ms); n += 1
        if nonempty(run(F1, pat)) and nonempty(run(F2, pat)):
            cand += 1; print("MODSURVIVOR", pat, flush=True)
        if n % 20 == 0: print("progress", n, pat, f"{time.time()-t0:.0f}s", flush=True)
print(f'R={R} NMAX={NMAX}: {n} patterns, {cand} survivors, {time.time()-t0:.0f}s', flush=True)
