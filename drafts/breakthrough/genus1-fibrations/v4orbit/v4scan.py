"""Mod-p scan version of v4orbit.py (R=1): for lam in F_p, the 4 forms h∘g (g in V4) as polynomials in a; rank<=3 iff all
4x4 minors of the (n+1)x4 coefficient matrix vanish -> gcd in F_p[a] -> roots.  Reports (lam, a) with the 4 forms
pairwise non-proportional (nontrivial relation).  usage: v4scan.py p NMAX"""
import sys, itertools, time
from sage.all import GF, PolynomialRing, matrix, gcd
p = int(sys.argv[1]); NMAX = int(sys.argv[2]); k = GF(p)
Ra = PolynomialRing(k, 'a'); a = Ra.gen(); S = PolynomialRing(Ra, ['X', 'Z']); X, Z = S.gens()
seen = set(); t0 = time.time(); tot = 0
for A in itertools.product([0, 3, 4, 5, 6], repeat=4):
    for m in range(5, 11):
        N = sum(A) + m
        if N > NMAX or all(A): continue  # all A>0: B^3 divides every term, gcd != 1
        orb = [A, (A[3], A[2], A[1], A[0]), (A[2], A[3], A[0], A[1]), (A[1], A[0], A[3], A[2])]
        if min(orb) in seen: continue
        seen.add(min(orb)); hits = []
        for lv in range(2, p):
            lam = k(lv)
            h = lambda X, Z: X**A[0] * (X - Z)**A[1] * (X - lam*Z)**A[2] * Z**A[3] * (X - a*Z)**m
            fs = [h(X, Z), h(lam*Z, X), h(X - lam*Z, X - Z), h(lam*X - lam*Z, X - lam*Z)]
            M = matrix(Ra, [[f.monomial_coefficient(X**i * Z**(N - i)) for f in fs] for i in range(N + 1)])
            g = Ra(0)
            for rows in itertools.combinations(range(N + 1), 4):
                g = gcd(g, M.matrix_from_rows(list(rows)).det())
                if g != 0 and g.degree() == 0: break
            if g == 0: hits.append((lv, 'ALL a')); continue
            for r, _ in g.roots():
                if r in (0, 1, lam): continue
                Mr = M.apply_map(lambda c: c(r))
                if Mr.rank() < 4 and all(Mr.matrix_from_columns([i, j]).rank() == 2 for i in range(4) for j in range(i)):
                    hits.append((lv, r))
        tot += 1
        if hits: print('PATTERN', A, m, 'N', N, 'hits', len(hits), hits[:6], flush=True)
print(f'p={p} NMAX={NMAX}: {tot} patterns, {time.time()-t0:.0f}s', flush=True)
