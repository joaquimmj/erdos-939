"""S2 component b = 3 (k=1), m root of 2m^3-10m^2+10m-5: is it a genuine (non-tangential) identity, and can it descend to Q
via an irrational symmetry centre (orbit O + E[2])?"""
from sage.all import QQ, PolynomialRing, NumberField, EllipticCurve, binomial
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 1"))
Z = PolynomialRing(QQ, 'z'); z = Z.gen()
K = NumberField(2*z**3 - 10*z**2 + 10*z - 5, 'm'); mm = K.gen()
q0, q1 = P1_of(1, m1); S = q0.parent(); X = S.gen(); B = S.base_ring()
E3 = q0 - (B(1) - B('b'))*X*q1/2 + B('b')*q1/2
W = PolynomialRing(K, 'X')
e = W([K(c.subs(b=3, m1=mm, m3=0)) if c != 0 else K(0) for c in E3.list()])
print('E3 =', e); print('factor of E3 over K:', e.factor())
E = EllipticCurve(QQ, [1-3, -3, -3, 0, 0]); print(E, 'j', E.j_invariant())
print('2-division poly factorization over Q:', E.division_polynomial(2).factor())
print('rank bounds over Q', E.rank_bounds(), ' torsion', E.torsion_subgroup().invariants())
