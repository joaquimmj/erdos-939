"""V4-orbit Price-type identities (C-model, c = 1).  V4 = <s1: t -> -t, s2: t -> 1/t> preserves the free set {0, oo}.
Terms: F, s1 F, s2 F, s1 s2 F with F(X, Y) = Y^b prod_e P_e(X, Y)^e (a = 0 WLOG), P_e monic in t = X/Y, P_e(0) != 0.
d = deg F must be even (d odd: the lift is D4 and the span has dimension 4 or <= 2, no minimal relation).
Rank <= 3  <=>  P_chi F = 0 for a character chi = (e1, e2):  f_i + e2 f_{d-i} = 0 for every i with (-1)^i = e1.
Unknowns: coefficients of the P_e (elementary symmetric functions of the roots).  Groebner over GF(p), saturated by
prod P_e(0); survivors re-solved over Q.  usage: v4scan.py maxn maxe maxb p"""
import sys, itertools
from sage.all import GF, QQ, PolynomialRing

def configs(maxn, maxe, maxb):
    for n in range(int(__import__('os').environ.get('MINN', 1)), maxn + 1):
        # exponent multiset: degrees n_e of P_e, sum n_e = n
        for es in itertools.combinations_with_replacement(range(5, maxe + 1), n):
            groups = {}
            for e in es: groups[e] = groups.get(e, 0) + 1
            L = sum(es)
            for b in range(0, maxb + 1):
                if (L + b) % 2: continue
                for e1 in (1, -1):
                    for e2 in (1, -1):
                        yield n, tuple(sorted(groups.items())), b, e1, e2

def system(K, grp, b, e1, e2):
    nv = sum(k for _, k in grp)
    R = PolynomialRing(K, ['c%d' % i for i in range(nv)] + ['t'], order='degrevlex')
    cs = R.gens()[:-1]; t = R.gens()[-1]
    F = R(1); j = 0; consts = []
    for e, k in grp:
        P = t**k + sum(cs[j + i] * t**i for i in range(k)); consts.append(cs[j]); j += k
        F *= P**e
    d = F.degree(t) + b
    f = [F.coefficient({t: i}) if i <= d - b else R(0) for i in range(d + 1)]
    eqs = [f[i] + e2 * f[d - i] for i in range(d + 1) if (-1)**i == e1 and i <= d - i]
    eqs = [q for q in eqs if q != 0]
    S = PolynomialRing(K, ['c%d' % i for i in range(nv)] + ['u'])
    eqs = [S(str(q)) for q in eqs]; consts = [S(str(c)) for c in consts]
    return S, eqs, consts, d

def decide(K, grp, b, e1, e2):
    S, eqs, consts, d = system(K, grp, b, e1, e2)
    if not eqs: return 'NOEQ', None, d, 0
    sat = S.gens()[-1]                      # Rabinowitsch: u * prod P_e(0) = 1
    for c in consts: sat *= c
    J = S.ideal(eqs + [sat - 1])
    if 1 in J.groebner_basis(): return 'EMPTY', None, d, len(eqs)
    J = J.elimination_ideal([S.gens()[-1]])
    return 'NONEMPTY', J, d, len(eqs)

if __name__ == '__main__':
    maxn, maxe, maxb, p = map(int, sys.argv[1:5])
    for n, grp, b, e1, e2 in configs(maxn, maxe, maxb):
        from sage.all import alarm, cancel_alarm
        try:
            alarm(int(__import__('os').environ.get('TMO', 60)))
            st, J, d, ne = decide(GF(p), grp, b, e1, e2)
            cancel_alarm()
        except BaseException as ex:
            cancel_alarm()
            if isinstance(ex, KeyboardInterrupt) and type(ex).__name__ != 'AlarmInterrupt': raise
            print('TIMEOUT n=%d grp=%s b=%d chi=(%d,%d)' % (n, grp, b, e1, e2), flush=True); continue
        if st == 'EMPTY': continue
        line = '%s n=%d grp=%s b=%d chi=(%d,%d) d=%d neq=%d' % (st, n, grp, b, e1, e2, d, ne)
        if J is not None: line += ' dim=%d' % J.dimension()
        print(line, flush=True)
