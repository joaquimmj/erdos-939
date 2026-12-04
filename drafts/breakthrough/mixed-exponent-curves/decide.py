"""Decide shape systems mod p (Groebner, Singular slimgb via passagemath), as in search/identities_general.py
(Price-type four-term identity sum l_i t^a_i prod (t-rho_j)^e_ij = 0, l_1 = 1, rho of label 0 = 1, saturation by
nonzero pairwise distinct roots and l2 l3 l4 via w).  Ideal (1) mod p => no complex solution with good reduction at p
(an identity over a number field reduces mod p for all but finitely many p; two primes used).
usage: decide.py infile outfile part nparts TIMEOUT   (restart-safe: skips line numbers already in outfile)"""
import sys, os
from sage.all import GF, PolynomialRing, matrix
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
import ast
inf, outf, part, nparts, TO = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
done = set()
if os.path.exists(outf):
    for l in open(outf):
        if l.split()[0].isdigit(): done.add(int(l.split()[0]))
PR = (536870909, 536870879)
def build(p, st, pat, L, minors=False):
    names = ['r%d' % i for i in range(1, L)] + ['l2', 'l3', 'l4', 'w']
    P = PolynomialRing(GF(p), names); G = P.gens()
    rts = [P(1)] + list(G[:L-1]); lam = (P(1),) + tuple(G[L-1:L+2]); w = G[L+2]
    tt = PolynomialRing(P, 't').gen()
    terms = []
    for i in range(4):
        a, es = pat[i]; f = tt**a
        for x, e in zip(st[i], es): f *= (tt - rts[x])**e
        terms.append(f)
    s = lam[1]*lam[2]*lam[3]
    for i in range(1, L):
        s *= rts[i]
        for j in range(i): s *= rts[i] - rts[j]
    if minors:
        cols = [f.list() for f in terms]; n = max(len(c) for c in cols)
        M = matrix(P, [[c[k] if k < len(c) else 0 for c in cols] for k in range(n)])
        s2 = s // (lam[1]*lam[2]*lam[3])
        return P.ideal(M.minors(4) + [1 - w*s2])
    F = sum(lam[i]*terms[i] for i in range(4))
    return P.ideal([c for c in F.list() if c != 0] + [1 - w*s])
def is_one(I):
    return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
out = open(outf, 'a')
for n, l in enumerate(open(inf)):
    if n % nparts != part or n in done: continue
    name, st, pat, d, ex, K, L = l.strip().split('|')[:7]
    st, pat, d, L = ast.literal_eval(st), ast.literal_eval(pat), int(d), int(L)
    res = []
    for p in PR:
        try:
            alarm(TO); one = is_one(build(p, st, pat, L)); cancel_alarm()
            res.append('ONE' if one else 'NOTONE')
        except AlarmInterrupt:
            try:
                alarm(TO); one = is_one(build(p, st, pat, L, True)); cancel_alarm()
                res.append('ONEm' if one else 'NOTONEm')
            except AlarmInterrupt:
                res.append('TIMEOUT')
        if res[-1].startswith('ONE'): break
    out.write(f'{n} {" ".join(res)} {l.strip()}\n'); out.flush()
