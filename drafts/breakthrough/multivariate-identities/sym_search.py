"""Symmetric four-term identities (V4 acting regularly on the four terms) in the orbifold frameworks.
Generator term f(X,Y) = prod_{special P} L_P^{m_P} * prod_j (X - rho_j Y)^{e_j}  (homogeneous degree d);
the four terms are f o g for g in V4 = {id, (X,Y)->(-X,Y), (X,Y)->(Y,X), (X,Y)->(-Y,X)}  (t -> t, -t, 1/t, -1/t).
Relation: f + l2 f o g2 + l3 f o g3 + l4 f o g4 = 0.  Unknowns rho_j (and tau), l2..l4.
SETS (special points, all with threshold TH, stable under V4):
  P   : {0, inf}, TH=1   (Price; calibration: must find the sqrt(5) identity)
  H   : {0, inf, 1, -1}, TH=3        (E4, harmonic)
  HI  : {0, inf, i, -i} as X, Y, X^2+Y^2 (Galois-stable) TH=3  -- exponent of X^2+Y^2 is one number
  HJ  : {1, -1, i, -i} as X^2-Y^2 ... we allow exps m1 (X-Y), m2 (X+Y), m3 (X^2+Y^2)
  G   : {tau, -tau, 1/tau, -1/tau} (tau unknown), TH=3
usage: sym_search.py SET LMAX DMAX"""
import sys, itertools, time
SET = sys.argv[1]; LMAX = int(sys.argv[2]); DMAX = int(sys.argv[3]); R = 5
from sage.all import QQ, GF, PolynomialRing
TH = 1 if SET == 'P' else 3

def make_ring(k, L):
    names = ['r%d' % j for j in range(L)] + (['tau'] if SET == 'G' else []) + ['l2', 'l3', 'l4', 'w']
    P = PolynomialRing(k, names, order='degrevlex'); S = PolynomialRing(P, 'X,Y'); return P, S

def special_forms(P, S):
    X, Y = S.gens()
    if SET == 'P': return [X, Y]
    if SET == 'H': return [X, Y, X - Y, X + Y]
    if SET == 'HI': return [X, Y, X**2 + Y**2]
    if SET == 'HJ': return [X - Y, X + Y, X**2 + Y**2]
    if SET == 'G':
        tau = P.gens()[-5]; return [X - tau*Y, X + tau*Y, tau*X - Y, tau*X + Y]

def degs():
    if SET == 'P': return [1, 1]
    if SET == 'H': return [1, 1, 1, 1]
    if SET == 'HI': return [1, 1, 2]
    if SET == 'HJ': return [1, 1, 2]
    if SET == 'G': return [1, 1, 1, 1]

def build(k, ms, es, d):
    L = len(es); P, S = make_ring(k, L); X, Y = S.gens(); G = P.gens()
    rho = G[:L]; lam = [P(1)] + list(G[L + (1 if SET == 'G' else 0):][:3]); w = G[-1]
    f = S(1)
    for F, m in zip(special_forms(P, S), ms): f *= F**m
    for r, e in zip(rho, es): f *= (X - r*Y)**e
    imgs = [f, f(-X, Y), f(Y, X), f(-Y, X)]
    tot = sum(l*g for l, g in zip(lam, imgs))
    eqs = [c for c in tot.coefficients()]
    sat = lam[1]*lam[2]*lam[3]
    for r in rho: sat *= r * (r**4 - 1)          # rho not 0, +-1, +-i  (not special / not fixed points)
    for i in range(L):
        for j in range(i):
            sat *= (rho[i] - rho[j]) * (rho[i] + rho[j]) * (rho[i]*rho[j] - 1) * (rho[i]*rho[j] + 1)
    if SET == 'G':
        tau = G[L]; sat *= tau * (tau**4 - 1)
        for r in rho: sat *= (r - tau)*(r + tau)*(r*tau - 1)*(r*tau + 1)
    return P.ideal(eqs + [1 - w*sat])

def is_one(I): return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))

if __name__ == '__main__':
    from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
    dg = degs(); ns = len(dg); t0 = time.time(); n = 0
    for d in range(5, DMAX + 1):
        nd = 0
        for L in range(0, LMAX + 1):
            for es in itertools.combinations_with_replacement(range(R, d + 1), L):
                rest = d - sum(es)
                if rest < 0: continue
                for ms in itertools.product(range(0, rest + 1), repeat=ns):
                    if sum(m*g for m, g in zip(ms, dg)) != rest: continue
                    if any(0 < m < TH for m in ms): continue
                    # no special point common to all four terms
                    if SET in ('P', 'H', 'HI') and ms[0] and ms[1]: continue      # 0 <-> inf orbit
                    if SET == 'H' and ms[2] and ms[3]: continue                     # 1 <-> -1 orbit
                    if SET == 'HJ' and ms[0] and ms[1]: continue
                    if SET == 'HI' and ms[2]: continue                              # X^2+Y^2 is V4-invariant
                    if SET == 'HJ' and ms[2]: continue
                    if SET == 'G' and sum(1 for m in ms if m) >= 4: continue
                    if L == 0: continue
                    n += 1; nd += 1
                    try:
                        alarm(60)
                        one = is_one(build(GF(536870909), ms, es, d)) or is_one(build(GF(536870879), ms, es, d))
                        cancel_alarm()
                    except AlarmInterrupt:
                        print('HARD', d, ms, es, flush=True); continue
                    if one: continue
                    I = build(QQ, ms, es, d)
                    if is_one(I): continue
                    print('SURVIVOR', SET, 'd', d, 'special', ms, 'nonfree', es, 'dim', I.dimension(), flush=True)
                    if I.dimension() <= 1:
                        try:
                            for pr in I.minimal_associated_primes(): print('   prime:', pr.gens(), flush=True)
                        except Exception as ex: print('   (decomp failed)', ex)
        print(f'{SET} d={d}: {nd} systems (total {n}), {time.time()-t0:.0f}s', flush=True)
