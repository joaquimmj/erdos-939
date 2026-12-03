"""Exact checks for the Kummer-theory sporadic-descent proofs (NOTES.md section 4).
(1) conic identity: (x+y+z)^5 - x^5 - y^5 - z^5 = 5(x+y)(y+z)(z+x)q,  q = x^2+y^2+z^2+xy+yz+zx.
(2) sqrt5 identity, case mu = zeta^i m, nu = zeta^j n (m, n rational): solve
    mu nu (1-s) + mu(-1-s) + nu(1+s) + (s-1) = 0   in Q(zeta5), s = 1 + 2(zeta + zeta^4) = sqrt5,
    with t = (mu+1)/(mu-1) = s (nu+1)/(nu-1); list all (i, j, m, n)."""
from sympy import symbols, expand, factor, Poly, solve, rem, S
x, y, z, w, m, n = symbols('x y z w m n')
q = x**2 + y**2 + z**2 + x*y + y*z + z*x
assert expand((x+y+z)**5 - x**5 - y**5 - z**5 - 5*(x+y)*(y+z)*(z+x)*q) == 0
print('(1) conic factorisation: exact OK')
Phi = w**4 + w**3 + w**2 + w + 1                       # zeta5 = w mod Phi
s = 1 + 2*(w + w**4)
assert rem(expand(s**2 - 5), Phi, w) == 0
sols = []
for i in range(5):
    for j in range(5):
        mu, nu = w**i*m, w**j*n
        E = rem(expand(mu*nu*(1-s) + mu*(-1-s) + nu*(1+s) + (s-1)), Phi, w)
        eqs = [e for e in Poly(E, w).all_coeffs() if e != 0]
        for sol in solve(eqs, [m, n], dict=True):
            sols.append((i, j, sol))
print('(2) sqrt5, all-cyclotomic case: solutions', sols)
