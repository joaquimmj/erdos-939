"""Exact analysis over Q of the systems v4scan.py leaves nonempty: minimal primes of the ideal (u eliminated),
and for each prime: degenerate if another character projection P_chi' F vanishes on it (two terms proportional,
rank <= 2), or a P_e has a repeated root / two P_e share a root (then the configuration is a different one).
usage: v4exact.py < scan_output"""
import sys, re, ast
from sage.all import QQ, GF, PolynomialRing
import os
FLD = GF(int(os.environ["P"])) if os.environ.get("P") else QQ
sys.path.insert(0, '.')
from v4scan import system

def proj(f, d, e1, e2):
    return [f[i] + e2 * f[d - i] for i in range(d + 1) if (-1)**i == e1]

for line in sys.stdin:
    if not line.startswith('NONEMPTY'): continue
    m = re.search(r'grp=(.*?) b=(\d+) chi=\((-?1),(-?1)\)', line)
    grp = ast.literal_eval(m.group(1)); b, e1, e2 = int(m.group(2)), int(m.group(3)), int(m.group(4))
    S, eqs, consts, d = system(FLD, grp, b, e1, e2)
    sat = S.gens()[-1]
    for c in consts: sat *= c
    J = S.ideal(eqs + [sat - 1]).elimination_ideal([S.gens()[-1]])
    # rebuild F over S to test other characters
    nv = sum(k for _, k in grp); cs = S.gens()[:nv]
    T = PolynomialRing(S, 't'); t = T.gen()
    F = T(1); j = 0; Ps = []
    for e, k in grp:
        P = t**k + sum(cs[j + i] * t**i for i in range(k)); j += k; Ps.append(P); F *= P**e
    f = [F[i] if i <= d - b else S(0) for i in range(d + 1)]
    for Q in J.minimal_associated_primes():
        G = Q.groebner_basis()
        red = lambda x: G.reduce(x) if hasattr(G, 'reduce') else Q.reduce(x)
        degen = []
        for a1 in (1, -1):
            for a2 in (1, -1):
                if (a1, a2) == (e1, e2): continue
                if all(Q.reduce(x) == 0 for x in proj(f, d, a1, a2)): degen.append((a1, a2))
        sq = []
        for P in Ps:
            if P.degree() > 1 and Q.reduce(P.discriminant()) == 0: sq.append('repeated root')
        for i in range(len(Ps)):
            for k in range(i + 1, len(Ps)):
                if Q.reduce(Ps[i].resultant(Ps[k])) == 0: sq.append('shared root')
        # common factor of the four terms (on this component): F and its images share a root
        com = []
        rev = lambda P: T(list(reversed(list(P))))          # t^k P(1/t)
        for name, img in (('s1', lambda P: P(-t)), ('s2', rev), ('s1s2', lambda P: rev(P)(-t))):
            if any(Q.reduce(P1.resultant(img(P2))) == 0 for P1 in Ps for P2 in Ps): com.append(name)
        if com: sq.append('shares a root with ' + '+'.join(com))
        if len(com) == 3:   # is some root common to all four terms?  r root of F, of F(-t), of rev F, of rev F(-t)
            W = PolynomialRing(FLD, list(S.variable_names()) + ['r']); r = W.gens()[-1]
            ev = lambda P, x: sum(W(str(cf)) * x**i for i, cf in enumerate(list(P)))
            evr = lambda P, x: sum(W(str(cf)) * x**(P.degree() - i) for i, cf in enumerate(list(P)))
            QW = [W(str(g)) for g in Q.gens()]
            c4 = False
            for P1 in Ps:
                for P2 in Ps:
                    for P3 in Ps:
                        for P4 in Ps:
                            I4 = W.ideal(QW + [ev(P1, r), ev(P2, -r), evr(P3, r), evr(P4, -r)])
                            if 1 not in I4.groebner_basis(): c4 = True
            sq.append('COMMON4' if c4 else 'no root common to all four')
        tag = 'DEGEN' + str(degen) if degen else ('MERGED ' + ','.join(sq) if sq else 'GENUINE')
        print(tag, 'grp=%s b=%d chi=(%d,%d) d=%d' % (grp, b, e1, e2, d), 'prime:', Q.gens(), flush=True)
