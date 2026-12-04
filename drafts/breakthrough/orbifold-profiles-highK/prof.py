"""Four-term identities sum_i l_i T_i = 0 of binary forms with an orbifold threshold profile.
Special points fixed: t=0 (form x), t=1 (form x-y), t=inf (form y), thresholds TH = (th0, th1, thinf) (0 = point unused).
Extra points: K incidences, unknown positions r_j, threshold THX (default 5); optional 4th special with unknown
position and threshold TH4 (profile (3,3,3,3)): it is extra label 0 with threshold TH4.
Each term: T_i = t^a0 (t-1)^a1 prod (t-r_j)^e_j, homogeneous degree d (a_inf = d - deg), exponents 0 or >= threshold.
Wronskian bound (any irreducible 4-term relation): d <= sum over incidences min(mu,2) - 6.
usage: prof.py th0 th1 thinf K [count] [TH4] ; env P=part/nparts
"""
import sys, itertools, time, os
th = tuple(int(a) for a in sys.argv[1:4]); K = int(sys.argv[4]); COUNT = len(sys.argv) > 5 and sys.argv[5] == 'count'
TH4 = int(sys.argv[6]) if len(sys.argv) > 6 else 0
THX = int(os.environ.get("THX", 5))
part, nparts = (int(v) for v in os.environ.get('P', '0/1').split('/'))
DMAX = int(os.environ.get('DMAX', 99))

def structures(K):
    """extra-label structures: 4 sorted label tuples, total size K, labels used in order, no label in all 4 terms.
    Up to relabelling (labels other than the TH4 label 0 are interchangeable) and term permutation."""
    seen = set()
    for sizes in itertools.product(range(K+1), repeat=4):
        if sum(sizes) != K: continue
        for L in range(0, K+1):
            for assign in itertools.product(*[itertools.combinations(range(L), k) for k in sizes]):
                used = sorted(set(x for t in assign for x in t))
                if used != list(range(L)): continue
                if L and any(all(l in t for t in assign) for l in range(L)): continue
                best = None
                for perm in itertools.permutations(range(L)):
                    if TH4 and L and perm[0] != 0: continue
                    c = tuple(sorted(tuple(sorted(perm[x] for x in t)) for t in assign))
                    if best is None or c < best: best = c
                if TH4 and (L == 0 or not any(0 in t for t in best)): continue
                if best not in seen: seen.add(best); yield best, L

def comps(n, ths):
    """exponent tuples e_k (0 or >= ths[k]; ths[k] = -1 means must be >= 1 and >= |ths|) summing to n"""
    if not ths:
        if n == 0: yield ()
        return
    t0 = ths[0]
    rng = [0] if t0 == 0 else (range(-t0, n+1) if t0 < 0 else [0] + list(range(t0, n+1)))
    for e in rng:
        for rest in comps(n - e, ths[1:]): yield (e,) + rest

def term_pats(labels, d, L):
    """(a0, a1, ainf, es) for a term carrying extra labels `labels`"""
    xth = tuple(-(TH4 if (TH4 and l == 0) else THX) for l in labels)   # extras present: exponent >= threshold
    sth = tuple(t if t else 0 for t in th)
    out = []
    for e in comps(d, sth + xth):
        a0, a1, ai = e[:3]
        # unused special (threshold 0) must have exponent 0: comps gives 0 only when th=0
        out.append((a0, a1, ai, e[3:]))
    return out

def wronski_ok(st, L, pat, d):
    """At each point the minimal order among the 4 terms is attained twice, so a point is a root of <= 2 terms.
    Wronskian of 3 terms (degree 3d-6) has order n2+n3-3 at P (n1=0<n2<n3 the orders in the span):
    single root mu: >= max(0,mu-2); two roots ma != mb: >= ma+mb-3; ma == mb: >= 2ma-2.  So sum_P c_P <= 3d-6."""
    tot = 0
    pts = [[p[s] for p in pat] for s in range(3)]
    for l in range(L):
        pts.append([p[3][st[i].index(l)] if l in st[i] else 0 for i, p in enumerate(pat)])
    for mus in pts:
        nz = [m for m in mus if m]
        if len(nz) > 2: return False
        if len(nz) == 1: tot += max(0, nz[0] - 2)
        elif len(nz) == 2:
            a, b = nz; tot += 2*a - 2 if a == b else a + b - 3
    return tot <= 3*d - 6

def point_mus(labels, p, L):
    return [p[0], p[1], p[2]] + [p[3][labels.index(l)] if l in labels else 0 for l in range(L)]

def cost(nz):
    if len(nz) == 1: return max(0, nz[0] - 2)
    if len(nz) == 2:
        a, b = nz; return 2*a - 2 if a == b else a + b - 3
    return 0

def gen_pats(st, L, tps, d):
    """incremental wronski_ok: point costs only grow when a term is added, so partial tuples are pruned"""
    lim = 3*d - 6; npts = 3 + L
    def rec(i, acc, cols):
        if i == 4:
            yield tuple(acc); return
        for p in tps[i]:
            if i and st[i] == st[i-1] and p >= acc[-1]: continue
            mu = point_mus(st[i], p, L); new = []; ok = True; tot = 0
            for k in range(npts):
                c = cols[k] + ([mu[k]] if mu[k] else [])
                if len(c) > 2: ok = False; break
                new.append(c); tot += cost(c)
            if ok and tot <= lim: yield from rec(i+1, acc + [p], new)
    yield from rec(0, [], [[] for _ in range(npts)])

def mincost(p):
    a0, a1, ai, es = p
    return sum(min(v, 2) for v in (a0, a1, ai) if v) + 2*len(es)

if not COUNT:
    from sage.all import QQ, GF, PolynomialRing
    def mkfield(k, L):
        names = ['r%d' % i for i in range(L)] + ['l2', 'l3', 'l4', 'w']
        P = PolynomialRing(k, names, order='degrevlex'); G = P.gens()
        tt = PolynomialRing(P, 't').gen()
        return P, G[:L], (P(1),) + tuple(G[L:L+3]), G[L+3], tt
    FIELDS = {}
    def system(k, st, L, pat, minors=False):
        key = (k, L)
        if key not in FIELDS: FIELDS[key] = mkfield(k, L)
        P, rts, lam, w, tt = FIELDS[key]
        terms = []
        for labels, (a0, a1, ai, es) in zip(st, pat):
            f = tt**a0 * (tt - 1)**a1
            for l, e in zip(labels, es): f *= (tt - rts[l])**e
            terms.append(f)
        s = lam[1]*lam[2]*lam[3]
        for i in range(L):
            s *= rts[i]*(rts[i] - 1)
            for j in range(i): s *= rts[i] - rts[j]
        if minors:
            from sage.all import matrix
            cols = [f.list() for f in terms]; n = max(len(c) for c in cols)
            M = matrix(P, [[c[q] if q < len(c) else 0 for c in cols] for q in range(n)])
            s2 = P(1)
            for i in range(L):
                s2 *= rts[i]*(rts[i] - 1)
                for j in range(i): s2 *= rts[i] - rts[j]
            return P.ideal(M.minors(4) + [1 - w*s2])
        F = sum(lam[i]*terms[i] for i in range(4))
        return P.ideal([c for c in F.list() if c != 0] + [1 - w*s])
    def is_one(I):
        return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
    F1, F2 = GF(536870909), GF(536870879)

n = cand = 0; t0 = time.time(); idx = 0
for st, L in structures(K):
    nst = 0
    for d in range(1, min(DMAX, 3*K + 3) + 1):
        tps = [term_pats(st[i], d, L) for i in range(4)]
        for pat in gen_pats(st, L, tps, d):   # Wronskian filter + equal-structure terms in decreasing order
            idx += 1
            if idx % nparts != part: continue
            n += 1; nst += 1
            if COUNT: continue
            one = is_one(system(F1, st, L, pat))
            if not one: one = is_one(system(F2, st, L, pat))
            if not one:
                cand += 1; print('MODSURVIVOR', st, d, pat, flush=True)
    print(f'structure {st} L={L}: {nst} systems, total {n}, cand {cand}, {time.time()-t0:.0f}s', flush=True)
print(f'th={th} TH4={TH4} K={K} part {part}/{nparts} FINISHED: {n} systems, {cand} survivors', flush=True)
