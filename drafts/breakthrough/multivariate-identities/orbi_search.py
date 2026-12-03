"""Four-term identities in the 'orbifold' frameworks for r = 5 (see NOTES.md).
T_i = lam_i * prod_{P special finite} (t - P)^{m_iP} * prod_j (t - rho_j)^{e_ij},  homogeneous degree d (mult. at infinity b_i).
Special points carry thresholds theta_P (exponent 0 or >= theta_P); other roots rho_j unknown, exponent >= R.
FRAMEWORKS (special points: value or 's' = unknown sigma, threshold):
  P : 0:1, inf:1                      (Price; scaling normalised by rho_1 = 1)
  I : 0:1, inf:2, -1:3                (icosahedral x^5 + y^3 = z^2)
  E3: 0:2, inf:2, -1:2                (Euclidean (3,3,3): A x^3 + B y^3 = C z^3, needs rank > 0)
  E4: 0:3, inf:3, -1:3, s:3           (Euclidean (2,2,2,2): intersection of two quadrics, needs rank > 0)
Enumerates all systems with excess = (d+1) - #unknowns <= XMAX that satisfy the Wronskian bound
d <= sum_{incidences} min(mu,2) - 6, no point common to the four terms, no two identical terms; decides each over
GF(p) (two primes), survivors exactly over Q.
usage: orbi_search.py FRAMEWORK XMAX DMAX [R]"""
import sys, itertools, time
FW = sys.argv[1]; XMAX = int(sys.argv[2]); DMAX = int(sys.argv[3]); R = int(sys.argv[4]) if len(sys.argv) > 4 else 5
SPECIAL = {'P': [(0, 1)], 'I': [(0, 1), (-1, 3)], 'E3': [(0, 2), (-1, 2)], 'E4': [(0, 3), (-1, 3), ('s', 3)]}[FW]
TINF = {'P': 1, 'I': 2, 'E3': 2, 'E4': 3}[FW]
U = sum(1 for p, _ in SPECIAL if p == 's'); NORM = 1 if FW == 'P' else 0   # unknowns removed by normalisation
NS = len(SPECIAL)

def okexp(m, th): return m == 0 or m >= th

def shapes(d):
    """per-term shapes: (special exps tuple (finite), nonfree exps sorted desc), b = rest >= 0 with threshold"""
    out = []
    def rec_sp(i, cur, left):
        if i == NS:
            for k in range(0, left // R + 1):
                for es in itertools.combinations_with_replacement(range(R, left + 1), k):
                    if sum(es) > left: continue
                    b = left - sum(es)
                    if okexp(b, TINF): out.append((tuple(cur), tuple(sorted(es, reverse=True)), b))
            return
        th = SPECIAL[i][1]
        for m in [0] + list(range(th, left + 1)):
            rec_sp(i + 1, cur + [m], left - m)
    rec_sp(0, [], d)
    return out

def score(sh):
    sp, es, b = sh
    return sum(min(m, 2) for m in sp if m) + sum(min(e, 2) for e in es) + (min(b, 2) if b else 0)

def systems(d):
    """yield (shapes4, labels4, L): labels4[i] = labels of the nonfree roots of term i, canonical first-use order."""
    S = shapes(d)
    S.sort(key=lambda s: -len(s[1]))
    n = len(S); kk = [len(s[1]) for s in S]; sc = [score(s) for s in S]
    Lmin = d - 2 - U + NORM - XMAX
    maxk_from = [max(kk[i:]) for i in range(n)]
    maxsc_from = [max(sc[i:]) for i in range(n)]
    def pick(i0, chosen, K, SC):
        r = 4 - len(chosen)
        if r == 0:
            yield list(chosen), K; return
        for i in range(i0, n):
            if K + r * maxk_from[i] < Lmin: return          # sorted by k desc: later shapes cannot help
            if SC + sc[i] + (r - 1) * maxsc_from[i] - 6 < d: continue
            chosen.append(i); yield from pick(i, chosen, K + kk[i], SC + sc[i]); chosen.pop()
    for combo, K in pick(0, [], 0, 0):
        sh = [S[c] for c in combo]
        if any(all(s[0][i] for s in sh) for i in range(NS)) or all(s[2] for s in sh): continue
        if d > sum(score(s) for s in sh) - 6: continue
        if NORM and K == 0: continue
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
        for labs, L in rec(0, [], 0):
            if L < Lmin: continue
            if any(all(l in lb for lb in labs) for l in range(L)): continue
            keyt = [(sh[i][0], tuple(sorted(zip(labs[i], sh[i][1]))), sh[i][2]) for i in range(4)]
            if len(set(keyt)) < 4: continue
            yield sh, labs, L

if __name__ == '__main__':
    from sage.all import QQ, GF, PolynomialRing
    PR = {}
    def ring(k, L):
        key = (k, L)
        if key not in PR:
            names = ['r%d' % j for j in range(L)] + (['sg'] if U else []) + ['l2', 'l3', 'l4', 'w']
            P = PolynomialRing(k, names, order='degrevlex'); PR[key] = (P, PolynomialRing(P, 't'))
        return PR[key]
    def build(k, sh, labs, L, d):
        P, Pt = ring(k, L); G = P.gens(); t = Pt.gen()
        rho = list(G[:L]); sg = G[L] if U else None; lam = [P(1)] + list(G[L + U:L + U + 3]); w = G[-1]
        if NORM: rho[0] = P(1)
        spv = [(P(v) if v != 's' else sg) for v, _ in SPECIAL]
        F = Pt(0)
        for i in range(4):
            f = Pt(lam[i])
            for v, m in zip(spv, sh[i][0]): f *= (t - v) ** m
            for l, e in zip(labs[i], sh[i][1]): f *= (t - rho[l]) ** e
            F += f
        sat = lam[1] * lam[2] * lam[3]
        allpts = spv + rho
        for a in range(len(allpts)):
            for c in range(a):
                x = allpts[a] - allpts[c]
                if x != 0 and not x.is_constant(): sat *= x
        return P.ideal([c for c in F.list() if c != 0] + [1 - w * sat])
    def is_one(I): return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
    from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
    import os; TLIM = float(os.environ.get('TLIM', 20))
    t0 = time.time(); n = 0; surv = []; hard = []
    for d in range(int(sys.argv[5]) if len(sys.argv) > 5 else R, DMAX + 1):
        nd = 0
        for sh, labs, L in systems(d):
            n += 1; nd += 1
            try:
                alarm(TLIM); one = is_one(build(GF(536870909), sh, labs, L, d)); cancel_alarm()
            except AlarmInterrupt:
                print('HARD', d, sh, labs, flush=True); hard.append((d, sh, labs)); continue
            if one: continue
            if is_one(build(GF(536870879), sh, labs, L, d)): continue
            I = build(QQ, sh, labs, L, d)
            if is_one(I): continue
            surv.append((d, sh, labs)); print('SURVIVOR', d, sh, labs, 'dim', I.dimension(), flush=True)
        print(f'{FW} R={R} d={d}: {nd} systems, total {n}, survivors {len(surv)}, hard {len(hard)}, {time.time()-t0:.0f}s', flush=True)
