"""The Z4-orbit identity found by z4scan.py (grp ((5,2),(6,2)), k = 3): exact data over Q(zeta8)."""
from sage.all import QQ, PolynomialRing, CyclotomicField, matrix
K = CyclotomicField(8, 'z'); z = K.gen(); i = z**2; r2 = z + z**7          # sqrt2
R = PolynomialRing(K, 't'); t = R.gen()
c3 = r2; c2 = 1; c0 = 1
c1 = (6543*c3**11 - 74390*c3**9 + 57120*c2*c3**7 + 244920*c3**7 - 262080*c2*c3**5 + 161280*c2**2*c3**3 - 288240*c3**5
      - 67200*c2*c3**3 - 322560*c2**2*c3 + 411440*c3**3 + 725760*c2*c3 - 935136*c3) / 286720
print('c1 =', c1)
P5 = t**2 + c1*t + c0; P6 = t**2 + c3*t + c2
G = P5**5 * P6**6
print('P5 roots field disc:', P5.discriminant(), ' P6 =', P6.factor())
terms = [G(i**j * t) for j in range(4)]
L = G.degree()
M = matrix(K, [[T[k] for k in range(L + 1)] for T in terms])
print('rank', M.rank()); ker = M.left_kernel().basis(); print('relation', ker)
assert sum(c * T for c, T in zip(ker[0], terms)) == 0
print('exact: relation verified, sum = 0')
