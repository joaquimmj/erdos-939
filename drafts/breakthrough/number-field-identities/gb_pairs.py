"""Groebner decision over Fp-bar of Galois-pair variants (see variants.py): each conjugate pair is a quadratic factor
q(t) = t^2 + s t + n in symmetric coordinates (s, n), so the system covers irreducible and split pairs alike.
Equations: coefficients of l1 T1 + l2 T2 + l3 T3 + T4 (in t); Rabinowitsch variable z inverts l1 l2 l3, every linear
root, pairwise differences, n, disc(q), q(r) and Res(q, q'). Base {1}  <=> no identity in this variant over Fp-bar.
usage: gb_pairs.py variants_file p [part nparts] [TL seconds]"""
import sys
from sage.all import GF, PolynomialRing, matrix
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
fn, p = sys.argv[1], int(sys.argv[2])
part, npart = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
TL = float(sys.argv[5]) if len(sys.argv) > 5 else 60
F = GF(p)

def parse(line):
    w = line.split(); vid, d, nf = int(w[0]), int(w[1]), int(w[2]); i = 3; fac = []
    for _ in range(nf):
        if w[i] == 'L': fac.append(('L', int(w[i+1]))); i += 2
        else: fac.append(('Q', int(w[i+1]), int(w[i+2]))); i += 3
    terms = []
    for _ in range(4):
        a, k = int(w[i]), int(w[i+1]); i += 2
        terms.append((a, [(int(w[i+2*j]), int(w[i+2*j+1])) for j in range(k)])); i += 2*k
    return vid, d, fac, terms

def systems(d, fac, terms):
    """yield (ring gens, equations) for each normalisation sub-case (mode 1 -> s = 0 or s = 1)"""
    cases = [[]]
    for j, f in enumerate(fac):
        if f[0] == 'Q' and f[1] == 1: cases = [c + [(j, sv)] for c in cases for sv in (0, 1)]
    for case in cases:
        sfix = dict(case)
        names = []
        for j, f in enumerate(fac):
            if f == ('L', 0): names.append('r%d' % j)
            if f[0] == 'Q':
                if f[1] == 0: names.append('s%d' % j)
                if f[1] in (0, 1): names.append('n%d' % j)
        names += ['l1', 'l2', 'l3', 'z', 't']
        R = PolynomialRing(F, names, order='degrevlex'); g = dict(zip(names, R.gens())); t = g['t']
        polys = []; lin = []; quads = []
        for j, f in enumerate(fac):
            if f[0] == 'L':
                r = g['r%d' % j] if f[1] == 0 else R(f[1]); polys.append(t - r); lin.append(r)
            else:
                mode, c0 = f[1], f[2]
                s = g['s%d' % j] if mode == 0 else R(sfix[j]) if mode == 1 else R(0)
                n = g['n%d' % j] if mode in (0, 1) else R(-1)
                u = t - c0; q = u**2 + s*u + n
                polys.append(q); quads.append(q)
        lam = [g['l1'], g['l2'], g['l3'], R(1)]
        S = sum(lam[i] * t**a * R.prod(polys[f]**e for f, e in fl) for i, (a, fl) in enumerate(terms))
        eqs = [c for c in S.polynomial(t).list()]
        cols = [(t**a * R.prod(polys[f]**e for f, e in fl)).polynomial(t).list() for a, fl in terms]
        n_ = max(len(c) for c in cols)
        M = matrix(R, [[c[k] if k < len(c) else 0 for c in cols] for k in range(n_)])
        # nonvanishing conditions (expressions free of t)
        cond = [g['l1'], g['l2'], g['l3']] + [x for x in lin if x not in (R(1), R(-1), R(2))]
        cond += [lin[a] - lin[b] for a in range(len(lin)) for b in range(a)]
        for q in quads:
            qq = q.polynomial(t); cond += [qq[0], qq[1]**2 - 4*qq[0]*qq[2]]
            cond += [q.subs(t=x) for x in lin]
        for a in range(len(quads)):
            for b in range(a): cond.append(quads[a].polynomial(t).resultant(quads[b].polynomial(t)))
        cond = [c for c in cond if not c.is_constant()]
        cl = [c for c in cond if c not in (g['l1'], g['l2'], g['l3'])]
        yield case, R.ideal([R(e) for e in eqs] + [g['z'] * R.prod(cond) - 1]), R.ideal(M.minors(4) + [g['z'] * R.prod(cl) - 1])

def is_one(I): return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))
out = sys.stdout
for k, line in enumerate(open(fn)):
    if k % npart != part: continue
    vid, d, fac, terms = parse(line)
    status = 'EXCLUDED'
    for case, I, Mi in systems(d, fac, terms):
        one = None
        for J in (Mi, I):     # minors first (lambdas eliminated), then the full system
            try:
                alarm(TL); one = is_one(J); cancel_alarm()
            except AlarmInterrupt:
                one = None; continue
            if one: break
        if one is None: status = 'TIMEOUT'; continue
        if not one:
            gb = []
            status = 'SURVIVOR'; out.write('SURVIVOR %d case %s gb %s\n' % (vid, case, list(gb)[:6])); break
    out.write('%s %d %s\n' % (status, vid, line.strip())); out.flush()
