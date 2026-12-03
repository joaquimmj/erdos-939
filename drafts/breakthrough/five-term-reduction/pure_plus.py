"""3+1 / 2+2 shapes: identities  F_1^N + ... + F_np^N + G_1 + ... + G_{4-np} = 0  of binary forms of degree d = N*k.
F_i: arbitrary forms of degree k (unknown coefficients; over C the constants c_i are absorbed: F^N).
G_j = lam_j * prod_P l_P^{e_j(P)}: support on finitely many points P (first three fixed at inf, 0, 1; others unknown rho),
  with Campana cost  sum_P c(min positive e at P) <= CMAX,  c(e) = 1 - 1/ceil(N/e) (0 if e >= N).
Saturated (Rabinowitsch) by: lam_j != 0, rho distinct from each other and from 0, 1; random combos of 2x2 minors of
(F_i, F_j) (all pairs non-proportional); no vanishing pair subsum T1+T2, T1+T3, T1+T4 (evaluated at a random t).
Each system: Groebner basis over GF(p) (p = 0: exactly over Q). Prints patterns whose ideal is NOT (1) ("SURVIVOR").
usage: pure_plus.py N k np p [CMAX] [only_pattern_index]"""
import sys, itertools, random, time
from fractions import Fraction as Fr
from sage.all import GF, QQ, PolynomialRing, alarm, cancel_alarm
from cysignals.signals import AlarmInterrupt
import os
TLIM = float(os.environ.get('TLIM', 120))

N, k, NP, P = map(int, sys.argv[1:5]); CMAX = Fr(sys.argv[5]) if len(sys.argv) > 5 else Fr(2)
ONLY = int(sys.argv[6]) if len(sys.argv) > 6 else None
d = N * k; NG = 4 - NP
import math
NW = (NG - 1) + 1 + math.comb(NP, 2) + (NP == 1) + 3
def cost(e): return Fr(0) if e >= N else 1 - Fr(1, -(-N // e))

def patterns():
    """multisets of columns (e_1..e_NG) != 0 with each row summing to d, cost <= CMAX; at most 2 terms vanish per point"""
    cols = [c for c in itertools.product(range(d + 1), repeat=NG) if any(c)]
    out = set()
    def rec(start, rows, acc):
        if all(r == d for r in rows):
            c = sum(cost(min(e for e in col if e)) for col in acc)
            if c <= CMAX: out.add(tuple(acc))
            return
        for i in range(start, len(cols)):
            col = cols[i]
            if any(rows[j] + col[j] > d for j in range(NG)): continue
            rec(i, [rows[j] + col[j] for j in range(NG)], acc + [col])
    rec(0, [0] * NG, [])
    if NG == 2:   # swap G1, G2
        out = {min(p, tuple(sorted((b, a) for a, b in p))) for p in out}
    return sorted(out)

def system(pat, p, seed=1):
    rnd = random.Random(seed)
    m = len(pat); nrho = max(0, m - 3)
    names = [f'f{i}_{j}' for i in range(NP) for j in range(k + 1)] + [f'l{j}' for j in range(1, NG)] + \
            [f'r{i}' for i in range(nrho)] + ['s', 't'] + [f'w{i}' for i in range(NW)]
    R = PolynomialRing(GF(p) if p else QQ, names, order='degrevlex'); g = R.gens()
    s, t = g[-2 - NW], g[-1 - NW]; W = list(g[-NW:]); facs = []
    F = [sum(g[i * (k + 1) + j] * s**j * t**(k - j) for j in range(k + 1)) for i in range(NP)]
    lam = [R(1)] + list(g[NP * (k + 1): NP * (k + 1) + NG - 1])
    rho = list(g[NP * (k + 1) + NG - 1: NP * (k + 1) + NG - 1 + nrho])
    lin = [t, s, s - t] + [s - r * t for r in rho]
    G = [lam[j] * R.prod(lin[q]**pat[q][j] for q in range(m)) for j in range(NG)]
    T = [f**N for f in F] + G
    S = sum(T)
    eqs = [S.coefficient({s: a, t: d - a}) for a in range(d + 1)]
    D = R(1); facs += list(lam[1:])
    for i, r in enumerate(rho):
        facs += [r * (r - 1) * R.prod(r - rr for rr in rho[:i])]
    for i, j in itertools.combinations(range(NP), 2):   # F_i, F_j non-proportional (random combo of minors)
        a = [g[i * (k + 1) + q] for q in range(k + 1)]; b = [g[j * (k + 1) + q] for q in range(k + 1)]
        facs.append(sum(R(rnd.randrange(1, p or 10**9)) * (a[x] * b[y] - a[y] * b[x]) for x, y in itertools.combinations(range(k + 1), 2)))
    if NP == 1: facs.append(sum(R(rnd.randrange(1, p or 10**9)) * c for c in g[:k + 1]))
    tv = R(rnd.randrange(2, p or 10**9))
    for j in (1, 2, 3):
        facs.append((T[0] + T[j]).subs({s: tv, t: 1}))
    facs = [f for f in facs if f.degree() > 0]
    assert len(facs) <= NW
    eqs += [W[i] * f - 1 for i, f in enumerate(facs)] + W[len(facs):]
    R2 = PolynomialRing(GF(p) if p else QQ, [n for n in names if n not in ('s', 't')], order='degrevlex')
    G2 = R2.gens(); phi = R.hom(list(G2[:-NW]) + [R2(0), R2(0)] + list(G2[-NW:]), R2)
    return R2.ideal([phi(e) for e in eqs])

if __name__ == '__main__':
    pats = patterns()
    print(f'N={N} k={k} np={NP} p={P} CMAX={CMAX}: {len(pats)} patterns', flush=True)
    t0 = time.time(); surv = 0
    for idx, pat in enumerate(pats):
        if ONLY is not None and idx != ONLY: continue
        t1 = time.time()
        I = system(pat, P)
        alarm(TLIM)
        try:
            gb = I.groebner_basis(); cancel_alarm()
        except (AlarmInterrupt, KeyboardInterrupt):
            print(f'{idx} {pat} TIMEOUT {TLIM}s', flush=True); surv += 1; continue
        one = (len(gb) == 1 and gb[0] == 1)
        c = sum(cost(min(e for e in col if e)) for col in pat)
        print(f'{idx} {pat} cost={c} -> {"(1)" if one else "SURVIVOR"} {time.time()-t1:.1f}s', flush=True)
        surv += not one
    print(f'done, survivors={surv}, {time.time()-t0:.0f}s')
