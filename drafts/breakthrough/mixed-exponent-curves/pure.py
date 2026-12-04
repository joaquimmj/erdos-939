"""Pure mixed-exponent curves: rational curves t -> (T1:T2:T3) in P^2 meeting each of the four lines with ALL contact
orders >= 5 (no free point at all: every rational t gives a solution up to the constants).  Each line i: a partition
of d into parts >= 5 (contact orders); points may coincide pairwise across lines (vertex points).  Two of the points
are placed at 0 and infinity (they become the a-/b-exponents), a third root is normalised to 1 (ms.py).
Filters: Theorem B (obstruction-theorem/plucker.py) excess >= 0.  usage: pure.py DMAX > out"""
import sys, itertools
sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/obstruction-theorem')
from plucker import excess
def parts(n, m=5):
    if n == 0: yield (); return
    for k in range(m, n + 1):
        for r in parts(n - k, k): yield (k,) + r      # nondecreasing
DMAX = int(sys.argv[1]); seen = set(); cnt = {}
for d in range(10, DMAX + 1):
    P = list(parts(d))
    for combo in itertools.combinations_with_replacement(range(len(P)), 4):
        lines = [P[c] for c in combo]
        pts = [(i, e) for i in range(4) for e in lines[i]]           # incidences
        N = len(pts)
        if N < (d + 6) / 2 - 0.01 * 0 and False: pass
        # vertex matchings: sets of disjoint pairs of incidences on different lines (at most 2 incidences per point)
        MMAX = 2 * N - d - 6      # each vertex point lowers 2 N1 + 3 N2 by one (Pluecker needs >= d + 6)
        if MMAX < 0: continue
        def matchings(rest, k):
            if not rest: yield []; return
            h, tl = rest[0], rest[1:]
            for m in matchings(tl, k): yield m
            if k == 0: return
            for j, g in enumerate(tl):
                if pts[g][0] != pts[h][0]:
                    for m in matchings(tl[:j] + tl[j+1:], k - 1): yield [(h, g)] + m
        for M in matchings(list(range(N)), MMAX):
            used = {x for pr in M for x in pr}
            points = [[pts[x]] for x in range(N) if x not in used] + [[pts[a], pts[b]] for a, b in M]
            if len(points) < 3: continue
            if 2 * (N - 2 * len(M)) + 3 * len(M) < d + 6: continue      # quick Pluecker necessary condition
            # choose the points at 0 and infinity: canonical choice = the first two points (any choice is equivalent
            # up to Moebius; we just need one), labels for the rest
            for z, w in [(0, 1)]:
                A = [0]*4; B = [0]*4
                for i, e in points[z]: A[i] = e
                for i, e in points[w]: B[i] = e
                st = [[] for _ in range(4)]; ex = [[] for _ in range(4)]; lab = 0
                for k, pt in enumerate(points):
                    if k in (z, w): continue
                    for i, e in pt: st[i].append(lab); ex[i].append(e)
                    lab += 1
                st = tuple(tuple(s) for s in st); pat = tuple((A[i], tuple(ex[i])) for i in range(4))
                if sum(1 for i in range(4) if not st[i]) >= 2: continue
                e_ = excess(st, pat, d)
                if e_ is None or e_ < 0: continue
                key = (d, tuple(sorted((tuple(sorted(lines[i])), ) for i in range(4))), tuple(sorted(tuple(sorted((a[1], b[1]))) for a, b in [(pts[x], pts[y]) for x, y in M])), st, pat)
                if key in seen: continue
                seen.add(key)
                L = lab; K = sum(len(s) for s in st)
                cnt[d] = cnt.get(d, 0) + 1
                print('pure', st, pat, d, d - L - 1, K, L, e_, sep='|')
print('#', cnt, file=sys.stderr)
