"""NEAR-identities (hyperbolic orbifold profiles close to Price), generalising search/identities_general.py:
    sum_i l_i t^a_i prod_{j in roots(i)} (t - rho_j)^e_ij = 0,
with e_ij >= 5 for every root label EXCEPT one 'defect' label whose multiplicities are only >= RD (and at least one < 5),
a_i in {0} u [A0, inf), b_i in {0} u [B0, inf)  (A0 = B0 = 1: 0 and infinity free as in the repo).
Profiles: RD=3,A0=B0=1 -> (5,5,2) (delta 1/10);  RD=2 -> (5,5,3);  RD=2,B0=2 -> (5,3,3).
Mod p only (two primes), per-system alarm; prints MODSURVIVOR / MODHARD.
usage: near_general.py RD A0 B0 K part nparts DMAX"""
import sys, itertools, time
RD, A0, B0, K, part, nparts, DMAX = (int(a) for a in sys.argv[1:8]); R_ = 5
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
    for es in itertools.product(range(RD, d+1), repeat=k):
        if sum(es) > d: continue
        for a in range(d - sum(es) + 1): yield a, es

if True:
    from sage.all import QQ, GF, PolynomialRing
    from functools import lru_cache
    from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
    names = ['r%d' % i for i in range(1, K)] + ['l2', 'l3', 'l4', 'w']
    class Field:
        """polynomials built directly over the base field (converting Q -> GF(p) leaks memory in Sage)"""
        def __init__(self, k):
            self.P = PolynomialRing(k, names); G = self.P.gens()
            self.rts = [self.P(1)] + list(G[:K-1]); self.lam = (self.P(1),) + tuple(G[K-1:K+2]); self.w = G[K+2]
            self.tt = PolynomialRing(self.P, 't').gen(); self.term = lru_cache(maxsize=3000)(self._term)
        def _term(self, labels, pat):
            a, es = pat; f = self.tt**a
            for x, e in zip(labels, es): f *= (self.tt - self.rts[x])**e
            return f
        def sat(self, L):
            l = self.lam; s = l[1]*l[2]*l[3]
            for i in range(1, L):
                s *= self.rts[i]
                for j in range(i): s *= self.rts[i] - self.rts[j]
            return s
        def minors(self, st, pat, L):
            """4x4 minors of the coefficient matrix of the four terms (the lambdas eliminated), saturated as above:
            (1) means the four terms are independent for every admissible choice of roots, so no relation at all"""
            from sage.all import matrix
            cols = [self.term(st[i], pat[i]).list() for i in range(4)]; n = max(len(c) for c in cols)
            M = matrix(self.P, [[c[k] if k < len(c) else 0 for c in cols] for k in range(n)])
            s = self.P(1)
            for i in range(1, L):
                s *= self.rts[i]
                for j in range(i): s *= self.rts[i] - self.rts[j]
            return self.P.ideal(M.minors(4) + [1 - self.w*s])
        def ideal(self, st, pat, L):
            F = sum(self.lam[i] * self.term(st[i], pat[i]) for i in range(4))
            return self.P.ideal([c for c in F.list() if c != 0] + [1 - self.w*self.sat(L)])
    # primes < 2^29: Singular handles them natively (larger ones leak ~8 KB per Groebner basis and run 2x slower);
    # the K = 5 mod-p run used 2147483629 and 2147483587
    FQ, F1, F2 = Field(QQ), Field(GF(536870909)), Field(GF(536870879))
    def is_one(I):   # slimgb is ~4x faster than std here; the ideal is (1) iff its Groebner basis has a nonzero constant
        return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
def okab(x, th): return x == 0 or x >= th
n = cand = hard = 0; t0 = time.time(); idx = 0
for nst, st in enumerate(structures(K)):
    L = 1 + max((x for t in st for x in t), default=0)
    for f_ in (F1, F2): f_.term.cache_clear()
    for d in range(RD, min(DMAX, 2*K + 6) + 1):
        for pat in itertools.product(*[list(exps(len(t), d)) for t in st]):
            A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
            if min(A) or min(B) or d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
            if not all(okab(a, A0) for a in A) or not all(okab(b, B0) for b in B): continue
            bad = {x for t, (a, es) in zip(st, pat) for x, e in zip(t, es) if e < 5}
            if len(bad) != 1: continue
            if any(st[i] == st[j] and pat[i] == pat[j] for i in range(4) for j in range(i)): continue
            if any(st[i] == st[j] and pat[i] < pat[j] for i in range(4) for j in range(i)): continue
            idx += 1
            if idx % nparts != part: continue
            n += 1
            try:
                alarm(2.0); one = is_one(F1.ideal(st, pat, L))
                if not one: one = is_one(F2.ideal(st, pat, L))
                cancel_alarm()
            except AlarmInterrupt:
                try: alarm(10.0); one = is_one(F1.minors(st, pat, L)); cancel_alarm()
                except AlarmInterrupt: hard += 1; print('MODHARD', st, d, pat, flush=True); continue
            if not one: cand += 1; print('MODSURVIVOR', st, d, pat, flush=True)
    print(f'RD={RD} A0={A0} B0={B0} K={K} structure {st} done: {n} systems, {cand} surv, {hard} hard, {time.time()-t0:.0f}s', flush=True)
print(f'FINISHED RD={RD} A0={A0} B0={B0} K={K} part {part}/{nparts}: {n} systems, {cand} surv, {hard} hard', flush=True)
