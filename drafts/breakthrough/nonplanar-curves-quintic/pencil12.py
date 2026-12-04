#!/home/user/sage-venv/bin/python
# Genus-7 fibrations of the Fermat quintic: moving classes (n,pa,D2) = (12,7,0) with h0 = 2 (two S4-orbits, k = 6, 8),
# from ../polynomial-fermat-quintic/deep (surv_G0_1_12.pkl, h0.py by an earlier agent).  Mod p: build the pencil
# G1 + lam G2 (degree-k forms through B, mod F), then the discriminant of the residual curves.  Usage: pencil12.py p
import sys, pickle, itertools
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; os.chdir(D0)
from h0 import kHminusB, setup, h0
from sage.all import GF, PolynomialRing, matrix, factor, vector
p = int(sys.argv[1]); R, U, L, Fq = setup(p)
surv = pickle.load(open('surv_G0_1_12.pkl', 'rb'))
h0s = [int(l.split('=')[-1]) for l in open('h0_G0_1_12_p101.txt') if l.startswith('n ')]
done = set(); out = []
for (n, pa, s, w, xf), hh in zip(surv, h0s):
    if (n, pa, s) != (12, 7, 0) or hh != 2: continue
    kk, ee = kHminusB(xf)
    if kk in done: continue
    done.add(kk)
    hp, J = h0(R, U, L, Fq, kk, ee); print('class k', kk, 'h0', hp, flush=True)
    mons = [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk]
    # degree-k part of J: J_k = span of g*m; reduce mod F (normal forms) and pick 2 independent classes
    gens = [g*m for g in J.groebner_basis() for m in [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk - g.degree()] if g.degree() <= kk]
    GF_ = R.ideal([Fq]).groebner_basis()
    red = [g.reduce(GF_) for g in gens]
    M = matrix(GF(p), [[r.monomial_coefficient(m) for m in mons] for r in red])
    Bs = M.row_space().basis()
    print(' dim J_k mod F =', len(Bs), flush=True)
    G = [sum(c*m for c, m in zip(b, mons)) for b in Bs]
    pickle.dump((kk, ee, [str(g) for g in G]), open('/home/user/erdos-939/drafts/breakthrough/nonplanar-curves-quintic/pencil12_k%d_p%d.pkl' % (kk, p), 'wb'))
