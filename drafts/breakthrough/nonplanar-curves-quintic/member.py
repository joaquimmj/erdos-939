#!/home/user/sage-venv/bin/python
# Unique / pencil members of a survivor class mod p (classes from h0run.py): residual of B in the k-ic section,
# decomposition over F_p, Hilbert polynomials, singular schemes, smooth-point test (absolute irreducibility),
# Singular genus.  Usage: member.py survfile p n pa D2
import sys, pickle, itertools
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; os.chdir(D0)
from h0 import kHminusB, setup, h0
from sage.all import GF, matrix, singular, PolynomialRing
surv = pickle.load(open(sys.argv[1], 'rb')); p = int(sys.argv[2]); key = tuple(int(a) for a in sys.argv[3:6])
K = GF(p); R, U, L, Fq = setup(p); singular.lib('normal.lib'); GFq = R.ideal([Fq]).groebner_basis()
def smooth_pt(I, Sg):
    for al in list(K)[:40]:
        Z = (I + R.ideal([U[0] - al*U[3]])).saturation(R.ideal(U))[0]
        if Z.dimension() != 1: continue
        for P in Z.minimal_associated_primes():
            if P.hilbert_polynomial() != 1: continue
            M = matrix(K, [[g.monomial_coefficient(u) for u in U] for g in P.gens() if g.degree() == 1])
            q = list(M.right_kernel().basis()[0])
            if not all(g(*q) == 0 for g in Sg.gens()): return q
    return None
seen = 0
for (n, pa, s, w, xf) in surv:
    if (n, pa, s) != key: continue
    seen += 1
    if seen > 1: break                      # classes of one key are Aut-related in all cases met so far (checked by h0)
    kk, ee = kHminusB(xf); hh, J = h0(R, U, L, Fq, kk, ee)
    mons = [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk]
    gens = [g*m for g in J.groebner_basis() if g.degree() <= kk for m in
            [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk - g.degree()]]
    M = matrix(K, [[g.reduce(GFq).monomial_coefficient(m) for m in mons] for g in gens])
    V = [sum(c*m for c, m in zip(b, mons)) for b in M.row_space().basis()]
    print('class', key, 'k', kk, 'h0', hh, len(V), flush=True)
    G = V[0]
    I = R.ideal([G, Fq]).quotient(J)
    print(' member HP', I.hilbert_polynomial(), flush=True)
    Jm0 = matrix(R, [[g.derivative(x) for x in U] for g in I.gens()])
    S0 = (I + R.ideal(Jm0.minors(2))).saturation(R.ideal(U))[0]
    print(" singular scheme of the member: HP", S0.hilbert_polynomial(), flush=True)
    for P in I.minimal_associated_primes():
        Pr = P.radical()
        Jm = matrix(R, [[g.derivative(x) for x in U] for g in Pr.gens()])
        Sg = (Pr + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        sl = Sg.hilbert_polynomial(); pt = smooth_pt(Pr, Sg) if sl != 0 else 'smooth'
        g = singular.genus(singular(Pr)) if pt else None
        print('  comp HP', P.hilbert_polynomial(), 'reduced', 'n/a', 'sing', sl, 'absirr', bool(pt), 'genus', g,
              'lowdeg', [f for f in Pr.gens() if f.degree() <= 2][:3], flush=True)
