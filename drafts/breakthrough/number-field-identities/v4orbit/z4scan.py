"""Z4-orbit Price-type identities, C-model g: t -> i t (fixed points 0, oo).  A rational order-4 Moebius map has its
fixed points conjugate in Q(i), so they are not free points (exponent 0 or >= 5 there), and the free set {0, oo} of
the rational model cannot meet a Z4-orbit of size < 4: the identity is pure.  Factors X^a Y^b at the fixed points are
Z4-semi-invariant and only shift the residue class, so: G(t) = prod_e P_e(t)^e (P_e monic, P_e(0) != 0, first constant
term normalised to 1 by t -> lambda t) and the four terms G(i^j t) are dependent iff all coefficients g_i with
i = k mod 4 vanish for some k.  Groebner over GF(p) (Rabinowitsch for prod P_e(0) != 0), then minimal primes mod p and
degeneracy checks (another class also vanishing = rank <= 2; repeated / shared roots).
usage: z4scan.py minn maxn maxe p"""
import sys, itertools
from sage.all import GF, PolynomialRing

def run(minn, maxn, maxe, p):
    K = GF(p)
    for n in range(minn, maxn + 1):
        for es in itertools.combinations_with_replacement(range(5, maxe + 1), n):
            grp = {}
            for e in es: grp[e] = grp.get(e, 0) + 1
            grp = tuple(sorted(grp.items())); nv = n
            S = PolynomialRing(K, ['c%d' % i for i in range(nv)] + ['u'])
            cs = S.gens()[:nv]; u = S.gens()[-1]
            T = PolynomialRing(S, 't'); t = T.gen()
            G = T(1); j = 0; Ps = []; consts = []
            for e, k in grp:
                P = t**k + sum(cs[j + i] * t**i for i in range(k)); consts.append(cs[j]); j += k; Ps.append(P); G *= P**e
            L = G.degree(); norm = [consts[0] - 1]
            sat = u
            for c in consts: sat *= c
            for k in range(4):
                eqs = [G[i] for i in range(L + 1) if i % 4 == k and G[i] != 0]
                J = S.ideal(eqs + norm + [sat - 1])
                if 1 in J.groebner_basis(): continue
                J = J.elimination_ideal([u])
                for Q in J.minimal_associated_primes():
                    others = [kk for kk in range(4) if kk != k and all(Q.reduce(G[i]) == 0 for i in range(L + 1) if i % 4 == kk)]
                    bad = []
                    for P in Ps:
                        if P.degree() > 1 and Q.reduce(P.discriminant()) == 0: bad.append('repeated')
                    for a in range(len(Ps)):
                        for b in range(a + 1, len(Ps)):
                            if Q.reduce(Ps[a].resultant(Ps[b])) == 0: bad.append('shared')
                    if not others and p % 4 == 1:   # root common to all four terms G(i^j t)?
                        I0 = K(-1).sqrt()
                        W = PolynomialRing(K, list(S.variable_names()) + ['r']); r = W.gens()[-1]
                        ev = lambda P, x: sum(W(str(cf)) * x**ii for ii, cf in enumerate(list(P)))
                        QW = [W(str(g)) for g in Q.gens()]
                        c4 = any(1 not in W.ideal(QW + [ev(Pa, r), ev(Pb, I0*r), ev(Pc, -r), ev(Pd, -I0*r)]).groebner_basis()
                                 for Pa in Ps for Pb in Ps for Pc in Ps for Pd in Ps)
                        if c4: bad.append('COMMON4')
                    tag = 'DEGEN%s' % others if others else ('MERGED ' + ','.join(bad) if bad else 'GENUINE')
                    print(tag, 'n=%d grp=%s k=%d L=%d neq=%d' % (n, grp, k, L, len(eqs)), 'prime:', Q.gens(), flush=True)

if __name__ == '__main__':
    run(*map(int, sys.argv[1:5]))
