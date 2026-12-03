"""K-bounded exhaustive search for four-term identities in the three-special-point orbifold frameworks (r = 5).
Special points 0, -1, inf with thresholds TH = (th0, th_m1, th_inf): exponent there is 0 or >= th.
  E3: (2,2,2)  -> A x^3 + B y^3 = C z^3 (genus 1, needs rank > 0)       [not reducible to Price]
  I : (1,3,2)  -> A x^5 + C z^2 = B y^3 (icosahedral, always infinite)  [reducible to Price via Klein forms]
  D : (2,3,3) etc. can be passed explicitly as three integers.
Nonfree roots rho_j (unknown, not 0, -1), exponent >= 5.  K = number of (term, nonfree root) incidences.
T_i = lam_i t^m0 (t+1)^m1 prod (t-rho)^e, homogeneous degree d (exponent at inf = d - deg).
Necessary conditions used (proved in NOTES.md, section 5): at most 2 terms vanish at any point; Wronskian bound
sum_{i,P} min(mu_iP, 2) >= d + 6.  Each system decided over GF(p1), then GF(p2), then exactly over QQ.
usage: ksearch.py th0 th1 thinf KMAX [TLIM]"""
import sys, itertools, time, os
E4 = os.environ.get("E4") == "1"   # 4th special point sigma (unknown), threshold TH4
TH4 = int(os.environ.get("TH4", 3))
TH = tuple(int(a) for a in sys.argv[1:4]); KMAX = int(sys.argv[4]); TLIM = float(sys.argv[5]) if len(sys.argv) > 5 else 30
R = int(os.environ.get("RR", 5))

def ok(m, th): return m == 0 or m >= th

def shapes(d, kmax):
    out = []
    for m0 in range(d + 1):
        if not ok(m0, TH[0]): continue
        for m1 in range(d + 1 - m0):
          if not ok(m1, TH[1]): continue
          for ms in (range(d + 1 - m0 - m1) if E4 else [0]):
            if not ok(ms, TH4): continue
            rest = d - m0 - m1 - ms
            for k in range(0, min(kmax, rest // R) + 1):
                for es in itertools.combinations_with_replacement(range(R, rest + 1), k):
                    if sum(es) > rest: continue
                    minf = rest - sum(es)
                    if ok(minf, TH[2]): out.append(((m0, m1, minf) + ((ms,) if E4 else ()), tuple(sorted(es, reverse=True))))
    return out

def score(sh): return sum(min(m, 2) for m in sh[0]) + 2 * len(sh[1])

SYMS = [p for p in itertools.permutations(range(3)) if all(TH[p[k]] == TH[k] for k in range(3))]
DLO = int(os.environ.get("DLO", 1)); DHI = int(os.environ.get("DHI", 999))

def systems(K):
    dmax = 2 * K + (10 if E4 else 6)        # from score <= 2K + 2*6 and score >= d + 6
    for d in range(max(1, DLO), min(dmax, DHI) + 1):
        S = shapes(d, K); idx = {s: i for i, s in enumerate(S)}
        def img(sh, p): return (tuple(sh[0][p[k]] for k in range(3)) + sh[0][3:], sh[1])
        for combo in itertools.combinations_with_replacement(range(len(S)), 4):
            sh = [S[c] for c in combo]
            if sum(len(s[1]) for s in sh) != K: continue
            # Moebius symmetry permuting the special points with equal thresholds: keep the minimal image only
            if any(tuple(sorted(idx[img(x, p)] for x in sh)) < combo for p in SYMS): continue
            if any(sum(1 for s in sh if s[0][k]) > 2 for k in range(4 if E4 else 3)): continue
            if sum(score(s) for s in sh) < d + 6: continue
            if all(len(s[1]) == 0 for s in sh) and False: pass
            slots = [len(s[1]) for s in sh]
            def rec(i, labs, L):
                if i == 4:
                    yield tuple(labs), L; return
                k = slots[i]
                for L2 in range(L, L + k + 1):
                    new = list(range(L, L2))
                    for old in itertools.combinations(range(L), k - len(new)):
                        for perm in set(itertools.permutations(tuple(old) + tuple(new))):
                            pos = [perm.index(x) for x in new]
                            if pos != sorted(pos): continue
                            yield from rec(i + 1, labs + [perm], L2)
            seen = set()
            for labs, L in rec(0, [], 0):
                if any(sum(1 for lb in labs if l in lb) > 2 for l in range(L)): continue
                # at a nonfree root shared by two terms nothing else may vanish there: automatic (roots distinct from specials)
                keyt = [(sh[i][0], tuple(sorted(zip(labs[i], sh[i][1])))) for i in range(4)]
                if len(set(keyt)) < 4: continue
                # canonical form under permutation of terms with relabelling (cheap dedup)
                ck = canon(keyt, L)
                if ck in seen: continue
                seen.add(ck)
                yield d, sh, labs, L

def canon(keyt, L):
    best = None
    for perm in itertools.permutations(range(4)):
        order = [];
        for i in perm:
            for l, e in sorted(keyt[i][1], key=lambda x: -x[1]):
                if l not in order: order.append(l)
        mp = {l: j for j, l in enumerate(order)}
        rep = tuple((keyt[i][0], tuple(sorted((mp[l], e) for l, e in keyt[i][1]))) for i in perm)
        rep = tuple(sorted(rep))
        if best is None or rep < best: best = rep
    return best

if __name__ == '__main__':
    from sage.all import QQ, GF, PolynomialRing
    from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
    PR = {}
    def ring(k, L):
        if (k, L) not in PR:
            names = ['r%d' % j for j in range(L)] + (['sg'] if E4 else []) + ['l2', 'l3', 'l4', 'w']
            P = PolynomialRing(k, names, order='degrevlex'); PR[(k, L)] = (P, PolynomialRing(P, 't'))
        return PR[(k, L)]
    def build(k, sh, labs, L, d):
        P, Pt = ring(k, L); G = P.gens(); t = Pt.gen()
        rho = list(G[:L]); U = 1 if E4 else 0; sg = G[L] if E4 else None; lam = [P(1)] + list(G[L + U:L + U + 3]); w = G[-1]
        F = Pt(0)
        for i in range(4):
            f = Pt(lam[i]) * t**sh[i][0][0] * (t + 1)**sh[i][0][1]
            if E4: f *= (t - sg)**sh[i][0][3]
            for l, e in zip(labs[i], sh[i][1]): f *= (t - rho[l])**e
            F += f
        sat = lam[1] * lam[2] * lam[3]
        if E4: sat *= sg * (sg + 1)
        for a in range(L):
            sat *= rho[a] * (rho[a] + 1) * ((rho[a] - sg) if E4 else 1)
            for c in range(a): sat *= rho[a] - rho[c]
        return P.ideal([c for c in F.list() if c != 0] + [1 - w * sat])
    def is_one(I): return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
    t0 = time.time(); n = 0; surv = []; hard = []
    for K in range(int(os.environ.get('KMIN', 0)), KMAX + 1):
        nk = 0
        dcur = None
        for d, sh, labs, L in systems(K):
            if d != dcur:
                if dcur is not None: print(f'  K={K} d={dcur} done, {nk} systems so far, {time.time()-t0:.0f}s', flush=True)
                dcur = d
            n += 1; nk += 1
            try:
                alarm(TLIM); one = is_one(build(GF(536870909), sh, labs, L, d)); cancel_alarm()
            except AlarmInterrupt:
                print('HARD', K, d, sh, labs, flush=True); hard.append((d, sh, labs)); continue
            if one: continue
            if is_one(build(GF(536870879), sh, labs, L, d)): continue
            I = build(QQ, sh, labs, L, d)
            if is_one(I): continue
            surv.append((d, sh, labs)); print('SURVIVOR', K, d, sh, labs, 'dim', I.dimension(), I.groebner_basis()[:6], flush=True)
        print(f'TH={TH} K={K}: {nk} systems, total {n}, survivors {len(surv)}, hard {len(hard)}, {time.time()-t0:.0f}s', flush=True)
