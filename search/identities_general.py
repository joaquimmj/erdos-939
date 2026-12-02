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
import os, ast
DONE = set(); PROG = {}; HARD = {}   # PROG: structure -> systems of this part already decided (workers are restarted: Singular leaks)
if os.environ.get('DONE') and os.path.exists(os.environ['DONE']):
    for l in open(os.environ['DONE']):
        if ' done: ' in l: DONE.add(ast.literal_eval(l.split('structure ', 1)[1].split(' done:')[0]))
        if l.startswith('PROGRESS '): st_, k_ = l[9:].rsplit(' ', 1); PROG[ast.literal_eval(st_)] = int(k_)
        if l.startswith('HARD '): st_, k_ = l[5:].rsplit(' ', 1); k_ = (ast.literal_eval(st_), int(k_)); HARD[k_] = HARD.get(k_, 0) + 1
# EXACT=1: decide exactly over Q, skipping the first SKIP structures. The worker writes the system it is on to
# DONE.cur; the supervisor kills a worker stuck on one system and appends 'HARD st loc' (left for separate treatment).
MODT = float(os.environ.get('MODT', 0)); MAXRSS = int(os.environ.get('MAXRSS', 0)); import resource; EXACT = os.environ.get('EXACT') == '1'; SKIP = int(os.environ.get('SKIP', 0)); CUR = (os.environ.get('DONE') or 'x') + '.cur'
def symmetries(st):
    """maps pat -> equivalent pat: relabellings + term permutations fixing st (any nonzero root can be scaled to 1,
    any lambda to 1), composed with t -> 1/t (swaps a and b). An identity for pat gives one for every image."""
    L = 1 + max((x for t in st for x in t), default=0); out = []
    for perm in itertools.permutations(range(L)):
        for order in itertools.permutations(range(4)):
            if tuple(tuple(sorted(perm[x] for x in st[o])) for o in order) != st: continue
            def f(pat, d, perm=perm, order=order):
                return tuple((pat[o][0], tuple(e for _, e in sorted(zip((perm[x] for x in st[o]), pat[o][1])))) for o in order)
            out.append(f)
    inv = lambda pat, d: tuple((d - a - sum(es), es) for a, es in pat)
    return out + [lambda pat, d, f=f: f(inv(pat, d), d) for f in out]

def canonical(st, syms, pat, d):   # keep one system per orbit: skip pat if an equivalent one is smaller
    return all(not st_sorted_less(st, g(pat, d), pat) for g in syms)

def st_sorted_less(st, q, pat):    # compare after the usual ordering of equal-structure terms
    key = lambda x: tuple(sorted(zip(st, x)))
    return key(q) < key(pat)

n = cand = 0; t0 = tp = tc = time.time(); idx = 0
if MODT: open(CUR, 'w').close()   # a stale CUR from an earlier worker would trip the supervisor's watchdog
# idx advance of each structure (all parts), cached so restarted workers skip finished structures without enumerating
CNT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'kgen', f'counts_R{R_}_K{K}.txt')
COUNTS = {ast.literal_eval(l.rsplit(' ', 1)[0]): int(l.rsplit(' ', 1)[1]) for l in open(CNT)} if os.path.exists(CNT) else {}
for nst, st in enumerate(structures(K)):
    if not COUNT and st in COUNTS and (st in DONE or (EXACT and nst < SKIP)): idx += COUNTS[st]; continue
    idx0 = idx
    L = 1 + max((x for t in st for x in t), default=0)
    if not COUNT:
        for f_ in (FQ, F1, F2): f_.term.cache_clear()
    loc = 0; syms = symmetries(st)
    dmin = max(R_*len(t) for t in st)
    for d in range(dmin, 2*K + 6 + 1):
        for pat in itertools.product(*[list(exps(len(t), d)) for t in st]):
            A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
            if min(A) or min(B) or d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
            if any(st[i] == st[j] and pat[i] == pat[j] for i in range(4) for j in range(i)): continue   # identical terms
            if any(st[i] == st[j] and pat[i] < pat[j] for i in range(4) for j in range(i)): continue    # equal structures: order them
            idx += 1
            if idx % nparts != part: continue
            n += 1; loc += 1
            if (EXACT or MODT) and time.time() - tc > 60: open(CUR, 'a').close(); os.utime(CUR); tc = time.time()   # alive while enumerating
            if COUNT or st in DONE or loc <= PROG.get(st, 0): continue
            if not canonical(st, syms, pat, d) or (EXACT and nst < SKIP): continue
            if loc % 20000 == 0 or time.time() - tp > 60:   # all systems before this one are decided
                print(f'PROGRESS {st} {loc - 1}', flush=True); tp = time.time()
                # Singular leaks ~0.5 GB/min here: exit right after a checkpoint, the supervisor restarts the part
                if MAXRSS and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > MAXRSS: sys.exit(0)
            if not EXACT and (st, loc) in HARD: print('MODHARD', st, loc, d, pat, flush=True); continue   # watchdog-killed
            if HARD.get((st, loc), 0) >= 2: print('UNRESOLVED', st, loc, d, pat, flush=True); continue
            if (st, loc) in HARD:      # exact Groebner over Q stuck on it: try the 4x4 minors (lambdas eliminated)
                with open(CUR, 'w') as fc: fc.write(f'{st} {loc}')
                if is_one(FQ.minors(st, pat, L)): print('MINORS', st, loc, d, pat, flush=True)
                else: print('UNRESOLVED', st, loc, d, pat, flush=True)
                continue
            # shortcut: decided modulo a 31-bit prime (exact Groebner over Q can take hours on a few systems); an ideal
            # != (1) over Q stays != (1) modulo all but finitely many p, so a solution over C is missed only if p is one
            # of those. Systems not excluded mod p are re-checked mod a second prime and then exactly over Q.
            if EXACT:
                with open(CUR, 'w') as fc: fc.write(f'{st} {loc}')
                # low degree: Groebner over Q of the full system often stalls, the minors (4 fewer unknowns) do not
                if d <= 2*K + 1 and is_one(FQ.minors(st, pat, L)): continue
                if not is_one(FQ.ideal(st, pat, L)): cand += 1; print('SURVIVOR', st, d, pat, flush=True)
                continue
            if MODT:   # the alarm does not always interrupt Singular: the supervisor kills a worker whose CUR is stale
                with open(CUR, 'w') as fc: fc.write(f'{st} {loc}')
            try:     # MODT seconds per system mod p (0: no limit); slower ones are logged MODHARD, decided apart
                if MODT: alarm(min(MODT, 0.5))
                one = is_one(F1.ideal(st, pat, L))
                if not one: one = is_one(F2.ideal(st, pat, L))
                if MODT: cancel_alarm()
            except AlarmInterrupt:   # full system slow (5-6 roots): the 4x4 minors (lambdas eliminated) usually take < 0.5 s
                try: alarm(MODT); one = is_one(F1.minors(st, pat, L)); cancel_alarm()
                except AlarmInterrupt: print('MODHARD', st, loc, d, pat, flush=True); continue
            if not one:      # survives modulo both primes: logged, analysed exactly over Q afterwards (can take hours)
                cand += 1; print('MODSURVIVOR', st, d, pat, flush=True)
    if st not in COUNTS:
        with open(CNT, 'a') as fc: fc.write(f'{st} {idx - idx0}\n')
    if st in DONE: continue
    print(f'R={R_} K={K} structure {st} done: {n} systems, {cand} not excluded, {time.time()-t0:.0f}s', flush=True)
print(f'R={R_} K={K} part {part}/{nparts} FINISHED: {n} systems, {cand} not excluded', flush=True)
