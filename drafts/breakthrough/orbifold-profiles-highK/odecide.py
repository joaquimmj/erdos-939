"""Decide the systems of oenum.py by Groebner bases mod two primes (then exactly over Q for survivors).
Builds on genus1-fibrations/prof.py and multivariate-identities/orbi_search.py (earlier waves of this repo).
usage: odecide.py th0 th1 thinf [th4] K  ; env P=part/nparts, TLIM=seconds per GB (default 60), DMIN, DMAX
Output lines: SURVIVOR / HARD / summary.  Restart-safe at the caller level (one output file per part).
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from oenum import systems
from sage.all import QQ, GF, PolynomialRing
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm

a = [int(x) for x in sys.argv[1:]]; TH, K = a[:-1], a[-1]
part, nparts = (int(v) for v in os.environ.get('P', '0/1').split('/'))
TLIM = float(os.environ.get('TLIM', 120)); DMIN = int(os.environ.get('DMIN', 0)); DMAX = int(os.environ.get('DMAX', 99))
U = 1 if len(TH) == 4 else 0
PR = {}

def build(k, d, terms):
    L = 1 + max([j for _, xs in terms for j, _ in xs], default=-1)
    key = (k, L)
    if key not in PR:
        names = ['r%d' % j for j in range(L)] + (['sg'] if U else []) + ['l2', 'l3', 'l4', 'w']
        P = PolynomialRing(k, names, order='degrevlex'); PR[key] = (P, PolynomialRing(P, 't'))
    P, Pt = PR[key]; G = P.gens(); t = Pt.gen()
    rho = list(G[:L]); lam = [P(1)] + list(G[L + U:L + U + 3]); w = G[-1]
    fin = [P(0), P(1)] + ([G[L]] if U else [])         # finite special points: 0, 1, (sigma); index 2 = inf
    spidx = [0, 1] + ([3] if U else [])
    F = Pt(0)
    for i, (sx, xs) in enumerate(terms):
        f = Pt(lam[i])
        for v, P_ in zip(fin, spidx): f *= (t - v) ** sx[P_]
        for j, e in xs: f *= (t - rho[j]) ** e
        assert f.degree() == d - sx[2]
        F += f
    pts = fin + rho
    sat = lam[1] * lam[2] * lam[3]
    for x in range(len(pts)):
        for y in range(x):
            z = pts[x] - pts[y]
            if not z.is_constant(): sat *= z
    return P.ideal([c for c in F.list() if c != 0] + [1 - w * sat])

import subprocess
SCR = os.environ.get('SCR', '/tmp') + '/ms%d' % os.getpid()

def ms_is_one(I):
    """msolve F4 (Berthomieu-Eder-Safey El Din) reduced GB mod p; True iff GB = [1]; None on timeout"""
    P = I.ring()
    with open(SCR + '.in', 'w') as fh:
        fh.write(','.join(map(str, P.gens())) + '\n' + str(P.base_ring().characteristic()) + '\n')
        fh.write(',\n'.join(str(g) for g in I.gens()) + '\n')
    try:
        subprocess.run(['msolve', '-g', '2', '-f', SCR + '.in', '-o', SCR + '.out'], timeout=TLIM,
                       capture_output=True, check=True)
    except subprocess.TimeoutExpired:
        return None
    out = open(SCR + '.out').read()
    body = out[out.rindex('#---') + 4:].strip()
    return body == '[1]:'

def is_one_sing(I):
    return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))

def decide(k, d, terms):
    if k is not QQ: return ms_is_one(build(k, d, terms))
    alarm(TLIM * 10)
    try:
        r = is_one_sing(build(k, d, terms)); cancel_alarm(); return r
    except AlarmInterrupt:
        return None

t0 = time.time(); n = 0; surv = 0; hard = 0
for idx, (d, terms) in enumerate(systems(TH, K)):
    if idx % nparts != part or not (DMIN <= d <= DMAX): continue
    n += 1
    r = decide(GF(536870909), d, terms)
    if r is None:
        hard += 1; print('HARD', d, terms, flush=True); continue
    if r: continue
    r = decide(GF(536870879), d, terms)
    if r: continue
    if r is None:
        hard += 1; print('HARD2', d, terms, flush=True); continue
    surv += 1
    rq = decide(QQ, d, terms)
    print('SURVIVOR', d, terms, 'Q:', {True: 'ONE', False: 'NOTONE', None: 'TIMEOUT'}[rq], flush=True)
print(f'TH={TH} K={K} part {part}/{nparts} FINISHED: {n} systems, {surv} survivors, {hard} hard, {time.time()-t0:.0f}s', flush=True)
