#!/home/user/sage-venv/bin/python
# Discriminant (mod p) of a genus-7 pencil from pencil12.py: singular points of the residual curves C_lam.
# Usage: disc12.py p k
import sys, pickle
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; here = os.getcwd(); os.chdir(D0)
from h0 import setup, divisor_ideal
from sage.all import GF, PolynomialRing, matrix, factor
p = int(sys.argv[1]); kk = int(sys.argv[2])
R, U, L, Fq = setup(p)
kk, ee, Gs = pickle.load(open(here + '/pencil12_k%d_p%d.pkl' % (kk, p), 'rb'))
J = divisor_ideal(R, U, L, Fq, ee)
S = PolynomialRing(GF(p), 'u0,u1,u2,u3,lam', order='degrevlex'); V = S.gens()[:4]; lam = S.gens()[4]
G1, G2 = [S(g) for g in Gs]
JS = S.ideal([S(g) for g in J.gens()])
I = S.ideal([G1 + lam*G2, S(Fq)]).saturation(JS)[0]
print('residual ideal computed, ngens', len(I.gens()), flush=True)
Jm = matrix(S, [[g.derivative(u) for u in V] for g in I.gens()])
Sg = (I + S.ideal(Jm.minors(2))).saturation(S.ideal(V))[0]
E = Sg.elimination_ideal(list(V))
print('k', kk, 'discriminant mod', p, ':', [factor(g) for g in E.gens()], flush=True)
# fibre at infinity
I2 = S.ideal([G2, S(Fq)]).saturation(JS)[0]
Jm2 = matrix(S, [[g.derivative(u) for u in V] for g in I2.gens()])
Sg2 = (I2 + S.ideal(Jm2.minors(2))).saturation(S.ideal(V))[0]
print('fibre lam=oo singular scheme dim', Sg2.dimension())
