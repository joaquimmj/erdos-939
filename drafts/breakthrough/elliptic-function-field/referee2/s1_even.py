# referee2: S1 case lambda1=lambda2, lambda3=lambda4 (EVEN parts proportional) -- omitted by h2_sym.py
import sys, os
from sage.all import QQ, PolynomialRing, matrix
os.chdir('..')
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 1"))
T = PolynomialRing(QQ, ['b', 'm1', 'm3'], order='degrevlex')
def even(k, m):
    q0, q1 = P1_of(k, m); S = q0.parent(); X = S.gen(); B = S.base_ring()
    return q0 - (B(1) - B('b'))*X*q1/2 + B('b')*q1/2
for k1, k3 in [(1,1),(1,2),(1,3),(1,4),(2,2),(2,3)]:
    ea, ec = even(k1, m1), even(k3, m3)
    M = matrix([[T(ea[i]) for i in range(6)], [T(ec[i]) for i in range(6)]])
    I = T.ideal([e for e in M.minors(2) if e != 0])
    J = I.saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0].saturation(T.ideal([T('m1-m3')]))[0]
    print((k1,k3), 'dim', J.dimension(), flush=True)
    if J.dimension() == 0:
        print('   comps', [(P.vector_space_dimension(), P.gens()[:3]) for P in J.minimal_associated_primes()], 'Qpts', J.variety(QQ))
    elif J.dimension() > 0:
        print('   comps', [P.gens() for P in J.minimal_associated_primes()])
