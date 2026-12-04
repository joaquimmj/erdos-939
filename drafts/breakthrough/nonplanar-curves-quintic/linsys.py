#!/home/user/sage-venv/bin/python
# Exhaustive mod-p scan of a moving linear system |D| on the Fermat quintic (Galois-fixed survivor classes of
# ../polynomial-fermat-quintic/deep, h0 machinery by an earlier agent).  For every member over F_p (all points of
# P^{h0-1}(F_p)): residual curve C = (G, F) : J_B, its Hilbert polynomial, and the length l of its singular scheme
# (I + 2x2 Jacobian minors).  A member is FLAGGED if HP != n t + 1 - pa (contains a base component / non-proper),
# or l >= LMIN.  Rigour note: a Q-curve of geometric genus <= 1 in |D| reduces to an F_p-member with delta >= pa - 1;
# for reduced members delta <= sum of Milnor numbers <= (4/3) tau, so l = tau >= 3(pa-1)/4 (char 0 bound used
# heuristically in char p: this scan is "mod p", flagged members get a full genus computation separately).
# Usage: linsys.py p n pa D2 LMIN [start stop]
import sys, pickle, itertools, time
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; here = os.getcwd(); os.chdir(D0)
from h0 import kHminusB, setup, h0
from sage.all import GF, PolynomialRing, matrix, ProjectiveSpace
p, n0, pa0, s0, LMIN = [int(a) for a in sys.argv[1:6]]
K = GF(p); R, U, L, Fq = setup(p)
surv = pickle.load(open('surv_G0_1_12.pkl', 'rb')) + pickle.load(open('surv_G0_13_13.pkl', 'rb'))
P = pickle.load(open('perms.pkl', 'rb'))
def act(pm, w):
    u = [0]*75
    for s in range(75): u[pm[s]] = w[s]
    return tuple(u)
seen = set(); GFq = R.ideal([Fq]).groebner_basis(); Rt = PolynomialRing(K, 't')
for (n, pa, s, w, xf) in surv:
    if (n, pa, s) != (n0, pa0, s0) or tuple(w) in seen: continue
    seen |= {act(pm, tuple(w)) for pm in P['perm'].values()}
    kk, ee = kHminusB(xf); hh, J = h0(R, U, L, Fq, kk, ee)
    if hh < 2: print('class rep: h0 =', hh, 'skip'); continue
    mons = [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk]
    gens = [g*m for g in J.groebner_basis() if g.degree() <= kk for m in
            [R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk - g.degree()]]
    M = matrix(K, [[g.reduce(GFq).monomial_coefficient(m) for m in mons] for g in gens])
    V = [sum(c*m for c, m in zip(b, mons)) for b in M.row_space().basis()]
    assert len(V) == hh
    print('class rep k=%d h0=%d sum e=%d; members %d' % (kk, hh, sum(ee), (p**hh-1)//(p-1)), flush=True)
    pts = list(ProjectiveSpace(K, hh-1).rational_points())
    a, b = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, len(pts))
    hist = {}; flagged = []; t0 = time.time()
    for idx in range(a, min(b, len(pts))):
        c = pts[idx]; G = sum(ci*v for ci, v in zip(c, V))
        I = R.ideal([G, Fq]).quotient(J)
        hp = I.hilbert_polynomial()
        if [int(x) for x in hp.list()] != [1 - pa, n]:
            flagged.append((idx, tuple(c), 'HP', str(hp))); continue
        Jm = matrix(R, [[g.derivative(x) for x in U] for g in I.gens()])
        S = (I + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        l = S.hilbert_polynomial(); l = int(l) if l.degree() <= 0 else 999
        hist[l] = hist.get(l, 0) + 1
        if l >= LMIN: flagged.append((idx, tuple(c), 'l', l))
    print(' singular-length histogram', sorted(hist.items()), ' time %.0fs' % (time.time() - t0))
    print(' flagged (%d):' % len(flagged))
    for f in flagged: print('  ', f)
    sys.stdout.flush()
