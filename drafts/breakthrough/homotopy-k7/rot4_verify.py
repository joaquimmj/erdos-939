# exact check: rho = -2 + sqrt(3), A = (t-1)^5 (t-rho)^5, sum_j i^j A(i^j t) == 0
from sympy import symbols, sqrt, I, expand, Poly
t = symbols('t'); rho = -2 + sqrt(3)
A = lambda x: (x - 1)**5*(x - rho)**5
S = expand(sum(I**j*A(I**j*t) for j in range(4)))
print('sum =', S)
P = Poly(expand(A(t)), t); print([ (k, P.coeff_monomial(t**k).simplify()) for k in (3, 7)])
