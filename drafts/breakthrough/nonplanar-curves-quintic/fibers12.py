#!/home/user/sage-venv/bin/python
# For every F_p-rational fibre of a genus-7 pencil (pencil12.py): decomposition over F_p, singular scheme, geometric genus
# (Singular normal.lib), smooth F_p-point test for absolute irreducibility.  Rigour: a Q-curve in the class reduces mod p
# to an F_p-rational fibre; if that fibre is absolutely irreducible of geometric genus g_p then g(C) >= g_p.
# Usage: fibers12.py p k [lam values...]   (default: all of P^1(F_p))
import sys, pickle
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; here = os.getcwd(); os.chdir(D0)
from h0 import setup, divisor_ideal
from sage.all import GF, PolynomialRing, matrix, singular
p = int(sys.argv[1]); kk = int(sys.argv[2]); K = GF(p)
R, U, L, Fq = setup(p)
kk, ee, Gs = pickle.load(open(here + '/pencil12_k%d_p%d.pkl' % (kk, p), 'rb'))
J = divisor_ideal(R, U, L, Fq, ee); G1, G2 = [R(g) for g in Gs]
singular.lib('normal.lib')
lams = [K(a) for a in sys.argv[3:]] if len(sys.argv) > 3 else list(K) + [None]
def smooth_pt(I, Sg):
    for al in K:
        Z = (I + R.ideal([U[0] - al*U[3]])).saturation(R.ideal(U))[0]
        R3 = PolynomialRing(K, 'w0,w1,w2'); W = R3.gens()
        Za = R3.ideal([g(W[0], W[1], W[2], 1) for g in Z.gens()])
        if Za.dimension() != 0: continue
        for P_ in Za.variety():
            q = [P_[W[0]], P_[W[1]], P_[W[2]], 1]
            if not all(g(*q) == 0 for g in Sg.gens()): return q
    return None
for lv in lams:
    G = G2 if lv is None else G1 + lv*G2
    I = R.ideal([G, Fq]).saturation(J)[0]
    comps = I.primary_decomposition()
    line = 'k %d lam %s: HP %s, %d F_p-components:' % (kk, lv, I.hilbert_polynomial(), len(comps))
    for P in comps:
        Q = P.radical()
        Jm = matrix(R, [[g.derivative(u) for u in U] for g in Q.gens()])
        Sg = (Q + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        sl = Sg.hilbert_polynomial(); sr = Sg.radical().hilbert_polynomial()
        g = singular.genus(singular(Q)) if (sl != 0 and sl.degree() <= 0 and int(sl) >= 5) else 'skip(l<5)'
        pt = smooth_pt(Q, Sg) if sl != 0 else 'smooth'
        line += ' [HP %s red %s singlen %s singpts %s genus %s smoothpt %s]' % (P.hilbert_polynomial(), P == Q, sl, sr, g, 'yes' if pt else 'NONE')
    print(line, flush=True)
