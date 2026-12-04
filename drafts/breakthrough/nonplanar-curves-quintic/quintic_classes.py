#!/home/user/sage-venv/bin/python
# Classes of the new elliptic quintics E+- (equintic.py) in NS(F) (37-coordinates of ../polynomial-fermat-quintic),
# their Aut(F)-orbit, and the effect on the survivor lists of deep/classes.py: a survivor D with D.E < 0 for an
# irreducible E with E^2 < 0 has E as a fixed component (so D is not an irreducible curve unless D = E).
# Intersections E.L computed mod 11 (good reduction; zeta10, sqrt5 in F_11): length of E cap L.
import sys, pickle, glob
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; os.chdir(D0)
from h0 import setup
from sage.all import load, QQ, vector, GF
from collections import Counter
p = 11; R, U, L, Fq = setup(p); u0,u1,u2,u3 = U
M, h, T, bQ, idx = load('../ns.sobj'); Tq = T.change_ring(QQ); piv = Tq.pivots(); Tb = Tq.matrix_from_columns(piv)
hx = M.change_ring(QQ).inverse() * vector(QQ, h)
P = pickle.load(open('perms.pkl', 'rb'))
def act(pm, w):
    v = [0]*75
    for s in range(75): v[pm[s]] = w[s]
    return tuple(v)
Es = []
for a in [GF(p)(3), GF(p)(7)]:             # roots of x^2 + x - 1 mod 11
    e = -1 - a
    I = R.ideal([u0*u1**2 + u0**2*u2 + u2**2*u3 + u1*u3**2, u1**2*u2 + u0*u2**2 + a*(u0*u1*u3 + u3**3),
                 u1**3 + u0*u1*u2 - a*(u0**2*u3 + u2*u3**2), u0**2*u1 + e*(u2**3 + u1*u2*u3) + u0*u3**2,
                 u0**3 - e*(u1*u2**2 + u1**2*u3) + u0*u2*u3])
    assert [int(c) for c in I.hilbert_polynomial().list()] == [0, 5] and Fq in I
    w = tuple(int((I + Ls).hilbert_polynomial()) if (I + Ls).dimension() > 0 else 0 for Ls in L)
    x = Tb.solve_left(vector(QQ, [w[k] for k in piv])); assert x * Tq == vector(QQ, w)
    print('E: w =', w, ' E^2 =', x*M*x, ' E.H =', x*M*hx)
    Es.append(w)
orb = set(Es); frontier = list(Es)
gens = list(P['diag'].values()) + list(P['perm'].values()) + list(P['gal'].values())
while frontier:
    w = frontier.pop(); 
    for g in gens:
        v = act(g, w)
        if v not in orb: orb.add(v); frontier.append(v)
print('Aut(F) x Gal orbit of elliptic-quintic classes:', len(orb))
X = [Tb.solve_left(vector(QQ, [w[k] for k in piv])) for w in orb]
pickle.dump(sorted(orb), open('/home/user/erdos-939/drafts/breakthrough/nonplanar-curves-quintic/quintic_classes.pkl', 'wb'))
for f in sorted(glob.glob('surv_*.pkl')):
    surv = pickle.load(open(f, 'rb'))
    killed = Counter(); kept = Counter()
    for (n, pa, s, w, xf) in surv:
        xv = vector(QQ, xf); mn = min(xv*M*xe for xe in X)
        if mn < 0 and not (n == 5 and pa == 1): killed[(n, pa, s)] += 1
        else: kept[(n, pa, s)] += 1
    print(f, ': killed by a quintic:', sorted(killed.items()))
    print('      still open:', sorted(kept.items()))
