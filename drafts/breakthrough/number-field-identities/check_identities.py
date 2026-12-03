"""exact checks of the formulas in NOTES.md sections 0-1"""
from sympy import symbols, sqrt, expand, simplify, Rational
X, Y, t = symbols('X Y t'); s = sqrt(5)
G = X**4 + 10*X**2*Y**2 + 5*Y**4
assert expand((X+Y)**5 + (X-Y)**5 - 2*X*G) == 0
assert expand((X+s*Y)**5 - (X-s*Y)**5 - 10*s*Y*G) == 0
assert expand(5*s*Y*((X+Y)**5 + (X-Y)**5) - X*((X+s*Y)**5 - (X-s*Y)**5)) == 0
k = -s/3; tau = lambda z: (z + k)/(1 + k*z)
assert simplify(tau(s) + s) == 0 and simplify(tau(-s) + s/2) == 0 and simplify(tau(1) - 1) == 0
cr = ((s-1)*(-s+1))/((s+1)*(-s-1))
assert simplify(cr - (7 - 3*s)/2) == 0
print('all identities check')
