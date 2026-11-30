"""Price-type identities for r = R, any number K of non-free roots (generalises identities_k4.py, identities_k4s1.py):
    sum_i l_i t^a_i prod_{j in roots(i)} (t - rho_j)^e_ij = 0,  homogeneous degree d, b_i = d - a_i - sum_j e_ij,
four terms, e_ij >= R, 0 and infinity free, min a = min b = 0, l_1 = 1, rho of the first label = 1.
Root structure: which terms carry which root labels (labels shared between terms = shared roots), K incidences.
Wronskian bound (notes/o3_identities.md): d <= 2K - 6 + sum min(a_i, 2) + sum min(b_i, 2).
Ideal = (1) after saturation by nonzero, pairwise distinct roots and l2 l3 l4: no relation over C.
usage: identities_general.py R K part nparts [count]
Resume: env DONE=<previous output file> skips the structures it reports as done (the run must append to it)."""
import sys, itertools, time
R_, K, part, nparts = (int(a) for a in sys.argv[1:5]); COUNT = len(sys.argv) > 5

def structures(K):
    """root-label structures: tuple of 4 sorted label tuples, sum of sizes K, labels 0..L-1 used in order of first use,
    no label in all four terms, not all four terms monomials-only; up to permutation of the terms (sorted canonically)."""
    seen = set()
    for sizes in itertools.product(range(K+1), repeat=4):
        if sum(sizes) != K or list(sizes) != sorted(sizes, reverse=True): continue
        for L in range(1, K+1):
            for assign in itertools.product(*[itertools.combinations(range(L), k) for k in sizes]):
                used = sorted(set(x for t in assign for x in t))
                if used != list(range(L)): continue
                if any(all(l in t for t in assign) for l in range(L)): continue          # common root
                # canonical form under relabelling + term permutation (brute force, L <= K small)
                best = None
                for perm in itertools.permutations(range(L)):
                    for order in itertools.permutations(range(4)):
                        c = tuple(tuple(sorted(perm[x] for x in assign[o])) for o in order)
                        ok = True; first = []
                        for t in c:
                            for x in t:
                                if x not in first: first.append(x)
                        if first != sorted(first): continue
                        if best is None or c < best: best = c
                if best is not None and best not in seen: seen.add(best); yield best

def exps(k, d):
    """(a, (e_1..e_k)) with e_j >= R and a + sum e <= d"""
    for es in itertools.product(range(R_, d+1), repeat=k):
        if sum(es) > d: continue
        for a in range(d - sum(es) + 1): yield a, es

if not COUNT:
    from sage.all import QQ, GF, PolynomialRing
    names = ['r%d' % i for i in range(1, K)] + ['l2', 'l3', 'l4', 'w']
    P = PolynomialRing(QQ, names); G = P.gens(); rts = [P(1)] + list(G[:K-1]); l2, l3, l4, w = G[K-1:]
    tt = PolynomialRing(P, 't').gen(); lam = (P(1), l2, l3, l4)
    PG = [PolynomialRing(GF(q), names) for q in (2147483629, 2147483587)]
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def lin(x, e): return (tt - rts[x])**e
    @lru_cache(maxsize=3000)
    def term(labels, pat):
        a, es = pat; f = tt**a
        for x, e in zip(labels, es): f *= lin(x, e)
        return f
import os, ast
DONE = set()
if os.environ.get('DONE') and os.path.exists(os.environ['DONE']):
    for l in open(os.environ['DONE']):
        if ' done: ' in l: DONE.add(ast.literal_eval(l.split('structure ', 1)[1].split(' done:')[0]))
n = cand = 0; t0 = time.time(); idx = 0
for st in structures(K):
    L = 1 + max((x for t in st for x in t), default=0)
    if not COUNT:
        term.cache_clear()
        sat = l2*l3*l4
        for i in range(1, L):
            sat *= rts[i]
            for j in range(i): sat *= rts[i] - rts[j]
    dmin = max(R_*len(t) for t in st)
    for d in range(dmin, 2*K + 6 + 1):
        for pat in itertools.product(*[list(exps(len(t), d)) for t in st]):
            A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
            if min(A) or min(B) or d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
            if any(st[i] == st[j] and pat[i] == pat[j] for i in range(4) for j in range(i)): continue   # identical terms
            if any(st[i] == st[j] and pat[i] < pat[j] for i in range(4) for j in range(i)): continue    # equal structures: order them
            idx += 1
            if idx % nparts != part: continue
            n += 1
            if COUNT or st in DONE: continue
            F = sum(lam[i] * term(st[i], pat[i]) for i in range(4))
            gens = [c for c in F.list() if c != 0] + [1 - w*sat]
            # shortcut: decided modulo a 31-bit prime (exact Groebner over Q can take hours on a few systems); an ideal
            # != (1) over Q stays != (1) modulo all but finitely many p, so a solution over C is missed only if p is one
            # of those. Systems not excluded mod p are re-checked mod a second prime and then exactly over Q.
            one = PG[0].ideal([PG[0](g) for g in gens]).is_one()
            if not one: one = PG[1].ideal([PG[1](g) for g in gens]).is_one()
            if not one: I = P.ideal(gens); one = I.is_one()
            if not one:
                cand += 1; print('CANDIDATE', st, d, pat, I.elimination_ideal([w]).gens()[:6], flush=True)
    if st in DONE: continue
    print(f'R={R_} K={K} structure {st} done: {n} systems, {cand} not excluded, {time.time()-t0:.0f}s', flush=True)
print(f'R={R_} K={K} part {part}/{nparts} FINISHED: {n} systems, {cand} not excluded', flush=True)
