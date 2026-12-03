# K = 8 identities with the order-4 rotation t -> i t: sum_j i^(-jm) A(i^j t) = 0, A = (t-1)^5 (t-rho)^5 (a = b = 0 forced
# by the Wronskian bound d <= 10 + 4 min(a,2) + 4 min(b,2) with all a equal, all b equal). Needs the coefficients of A
# in one residue class m mod 4 to vanish.
from sympy import symbols, Poly, gcd, factor
t, r = symbols('t r')
A = Poly(((t-1)**5*(t-r)**5).expand(), t)
for m in range(4):
    cs = [A.coeff_monomial(t**k) for k in range(11) if k % 4 == m]
    g = cs[0]
    for c in cs[1:]: g = gcd(g, c)
    print(m, factor(g))
