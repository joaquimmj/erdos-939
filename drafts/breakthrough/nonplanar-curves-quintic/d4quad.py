#!/home/user/sage-venv/bin/python
# Symmetric members of the degree-8 moving class 2H - L - L' on the Fermat quintic F (L: u0+u1=u2+u3=0,
# L': u0+u2=u1+u3=0, meeting at (1,-1,-1,1)).  Stabiliser of {L, L'} in S4 = D4 (fixes the partition {03|12}).
# Decompose the 5-dim space V of quadrics through L u L' into D4-character spaces.
from sage.all import QQ, PolynomialRing, matrix, SymmetricGroup, PermutationGroup, vector
import itertools
R = PolynomialRing(QQ, 'u0,u1,u2,u3'); U = R.gens()
IL = R.ideal([U[0]+U[1], U[2]+U[3]]).intersection(R.ideal([U[0]+U[2], U[1]+U[3]]))
mons = [R.monomial(*a) for a in itertools.product(range(3), repeat=4) if sum(a) == 2]
cands = [g*m for g in IL.gens() if g.degree() == 1 for m in U] + [g for g in IL.gens() if g.degree() == 2]
M = matrix(QQ, [[q.monomial_coefficient(m) for m in mons] for q in cands]); B = M.row_space().basis()
V = [sum(c*m for c, m in zip(b, mons)) for b in B]; print('dim V =', len(V))
S4 = SymmetricGroup(4)
def perm_poly(g, f):  # g permutes indices 1..4 -> u_{g(i)}
    return f(*[U[g(i+1)-1] for i in range(4)])
D4 = [g for g in S4 if all(perm_poly(g, q) in IL for q in V)]
print('stabiliser order', len(D4))
G = PermutationGroup(D4)
def coords(f): return matrix(QQ, [[b for b in B]]).solve_left(vector(QQ, [f.monomial_coefficient(m) for m in mons])) if False else \
    matrix(QQ, B).solve_left(vector(QQ, [f.monomial_coefficient(m) for m in mons]))
gens = G.gens()
mats = {g: matrix(QQ, [coords(perm_poly(g, v)) for v in V]).transpose() for g in gens}
# characters: each generator acts by +-1
for signs in itertools.product([1, -1], repeat=len(gens)):
    W = None
    for g, s in zip(gens, signs):
        K_ = (mats[g] - s).right_kernel()
        W = K_ if W is None else W.intersection(K_)
    if W.dimension() > 0:
        print('character', dict(zip([str(g) for g in gens], signs)), 'dim', W.dimension(),
              'members:', [sum(c*v for c, v in zip(w, V)).factor() for w in W.basis()])
