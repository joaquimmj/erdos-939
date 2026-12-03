# exact check over Q(sqrt5) of the E4 survivor (sg = -5)
from sage.all import QQ, NumberField, PolynomialRing
x = PolynomialRing(QQ, 'x').gen(); K = NumberField(x**2 - 5, 's'); s = K.gen()
t = PolynomialRing(K, 't').gen()
r0, r1 = s, -s
l2 = [v for v in (x**2 + 18*x + 1).roots(K, multiplicities=False)]
for L2 in l2:
    # solve the remaining linear system for l3, l4 exactly
    A = PolynomialRing(K, 'a,b'); a, b = A.gens(); At = PolynomialRing(A, 'T'); T = At.gen()
    F = (T - r0)**6 + L2*(T - r1)**6 + a*(T + 1)**3 + b*T**3*(T + 5)**3
    from sage.all import ideal
    V = ideal(F.list()).variety()
    for sol in V:
        G = (t - r0)**6 + L2*(t - r1)**6 + sol[a]*(t + 1)**3 + sol[b]*t**3*(t + 5)**3
        print('l2 =', L2, ' l3 =', sol[a], ' l4 =', sol[b], ' identity == 0:', G == 0)
