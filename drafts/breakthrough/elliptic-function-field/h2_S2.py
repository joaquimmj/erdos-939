"""h = 2, case S2: A1={Q1,-Q1}, A2={Q2,-Q2} (iota-invariant, s = (x-x_i)^5), A3 in |O+kP|, A4 = iota A3.
Identity  alpha s1 + beta s2 + gamma (s3 + s3 o iota) = 0  <=>  even part E3(x) of s_{A3} has binary Waring rank <= 2:
3x3 minors of the 3x4 Hankel (catalecticant) matrix vanish; remove E3 with a repeated root (tangential closure).
Unknowns b, m. usage: h2_S2.py k"""
import sys
from sage.all import QQ, PolynomialRing, matrix, binomial
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 1"))
k = int(sys.argv[1])
T = PolynomialRing(QQ, ['b', 'm1', 'm3'], order='degrevlex')
q0, q1 = P1_of(k, m1)
# s = q0 + y q1 = (q0 - (a1 x + a3) q1/2) + u q1/2 ; even part:
S = q0.parent(); X = S.gen(); B = S.base_ring()
E3 = q0 - (B(1) - B('b'))*X*q1/2 - (-B('b'))*q1/2
a = [T(E3[i]) / binomial(5, i) for i in range(6)]
H = matrix(T, [[a[r + c] for c in range(4)] for r in range(3)])
I = T.ideal(H.minors(3) + [T('m3')])
J = I.saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0]
print('k =', k, 'dim', J.dimension())
for P in J.minimal_associated_primes():
    print('  comp dim', P.dimension(), 'vdim', P.vector_space_dimension() if P.dimension() == 0 else '-', P.gens())
print('  Q-points:', J.variety(QQ) if J.dimension() == 0 else 'positive-dim')
