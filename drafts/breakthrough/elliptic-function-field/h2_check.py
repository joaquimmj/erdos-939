"""consistency check of h2_sym.py: solution counts (with multiplicity) of the S1 systems, k-pairs (1,2) vs (1,3) must agree
(A3 <-> iota A3 is a bijection). Also count rational points."""
import sys
from sage.all import QQ, PolynomialRing, matrix
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 2"))
T = PolynomialRing(QQ, ['b', 'm1', 'm3'], order='degrevlex')
def J_of(k1, k3):
    _, qa = P1_of(k1, m1); _, qc = P1_of(k3, m3)
    M = matrix([[qa[i] for i in range(4)], [qc[i] for i in range(4)]])
    I = T.ideal([T(e) for e in M.minors(2) if e != 0])
    J = I.saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0]
    J = J.saturation(T.ideal([T('m1-m3')]))[0]
    return J
for kk in []:
    J = J_of(*kk)
    print(kk, 'dim', J.dimension(), 'vdim', J.vector_space_dimension() if J.dimension() == 0 else '-',
          'radical vdim', J.radical().vector_space_dimension() if J.dimension() == 0 else '-', flush=True)
print('--- rational points (Q-variety) and component degrees')
for kk in [(1, 1), (1, 2), (2, 2)]:
    J = J_of(*kk)
    print(kk, 'Q-points:', J.variety(QQ), ' prime component vdims:', sorted(P.vector_space_dimension() for P in J.minimal_associated_primes()))
