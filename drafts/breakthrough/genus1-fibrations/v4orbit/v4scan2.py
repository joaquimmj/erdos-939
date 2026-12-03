"""R=2 version: h = X^A0 (X-Z)^A1 (X-lam Z)^AL Z^AI (X-a1 Z)^m1 (X-a2 Z)^m2; loop lam, a1 in F_p, gcd in F_p[a2].
usage: v4scan2.py p NMAX"""
import sys, itertools, time
from sage.all import GF, PolynomialRing, matrix, gcd
p = int(sys.argv[1]); NMAX = int(sys.argv[2]); k = GF(p)
Ra = PolynomialRing(k, 'b'); b = Ra.gen(); S = PolynomialRing(Ra, ['X', 'Z']); X, Z = S.gens()
seen = set(); t0 = time.time(); tot = 0
for A in itertools.product([0, 3, 4], repeat=4):
    for m1, m2 in [(5, 5), (5, 6), (6, 6), (5, 7)]:
        N = sum(A) + m1 + m2
        if N > NMAX or all(A): continue  # all A>0: B^3 divides every term, gcd != 1
        orb = [A, (A[3], A[2], A[1], A[0]), (A[2], A[3], A[0], A[1]), (A[1], A[0], A[3], A[2])]
        if (min(orb), m1, m2) in seen: continue
        seen.add((min(orb), m1, m2)); hits = []
        for lv in range(2, p):
            lam = k(lv)
            for av in range(2, p):
                a1 = k(av)
                if a1 == lam: continue
                h = lambda X, Z: X**A[0]*(X-Z)**A[1]*(X-lam*Z)**A[2]*Z**A[3]*(X-a1*Z)**m1*(X-b*Z)**m2
                fs = [h(X, Z), h(lam*Z, X), h(X - lam*Z, X - Z), h(lam*X - lam*Z, X - lam*Z)]
                M = matrix(Ra, [[f.monomial_coefficient(X**i * Z**(N - i)) for f in fs] for i in range(N + 1)])
                g = Ra(0)
                for rows in itertools.combinations(range(N + 1), 4):
                    g = gcd(g, M.matrix_from_rows(list(rows)).det())
                    if g != 0 and g.degree() == 0: break
                if g == 0: continue   # a2 free: degenerate (e.g. trivial), ignore
                for r, _ in g.roots():
                    if r in (0, 1, lam): continue
                    Mr = M.apply_map(lambda c: c(r))
                    if Mr.rank() < 4 and all(Mr.matrix_from_columns([i, j]).rank() == 2 for i in range(4) for j in range(i)):
                        hits.append((lv, av, r))
        tot += 1
        print('PATTERN', A, (m1, m2), 'N', N, 'hits', len(hits), hits[:6], f'{time.time()-t0:.0f}s', flush=True)
print(f'p={p} NMAX={NMAX}: {tot} patterns, {time.time()-t0:.0f}s', flush=True)
