"""Exact checks (sympy) of every polynomial identity displayed in the paper.
Each check reduces the difference of the two sides to 0, modulo the minimal polynomial of the
algebraic number involved. Run: python3 check_identities.py  (prints OK lines, asserts otherwise)."""
from sympy import symbols, expand, rem, sqrt, I, Rational, binomial, Poly
X, Y, Z, t, s, w, x, y, z = symbols('X Y Z t s w x y z')

def zero_mod(expr, var, minpoly):
    return rem(Poly(expand(expr), var), Poly(minpoly, var)).is_zero

checks = []
# Price, r = 5 (shows why it gives four terms)
checks.append(('price r=5', expand((X+Y)**5 - (X-Y)**5 - (10*X**4*Y + 20*X**2*Y**3 + 2*Y**5)) == 0))
# general Price identity for r = 6..12
ok = True
for r in range(6, 13):
    rhs = (X-Y)**r + sum(2*binomial(r, j)*X**(r-j)*Y**j for j in range(1, r+1, 2))
    ok &= expand((X+Y)**r - rhs) == 0
checks.append(('price r=6..12', ok))
# K = 4 identity over Q(sqrt 5)
checks.append(('sqrt5 K=4', zero_mod(5*s*Y*((X+Y)**5 + (X-Y)**5) - X*((X+s*Y)**5 - (X-s*Y)**5), s, s**2-5)))
# classical factorisation behind the conic
checks.append(('conic factorisation', expand((x+y+z)**5 - x**5 - y**5 - z**5
               - 5*(x+y)*(y+z)*(z+x)*(x**2+y**2+z**2+x*y+y*z+z*x)) == 0))
# K = 6 conic identity over Q(omega), omega^2 + omega + 1 = 0
checks.append(('conic K=6 over Q(omega)', zero_mod((t**2-t-2)**5 + w*(w**2*t**2-w*t-2)**5
               + w**2*(w*t**2-w**2*t-2)**5 + 243*t**5, w, w**2+w+1)))
# K = 8 tetrahedral identity: sum_j i^j A(i^j t), A = (t-1)^5 (t+2-sqrt3)^5
A = lambda u: (u-1)**5*(u+2-s)**5
e = expand(sum(I**j*A(I**j*t) for j in range(4)))
checks.append(('tetrahedral K=8', zero_mod(e, s, s**2-3)))
# F1 identity
checks.append(('F1', expand((X+Y)**5 + (Y-X)**5 + 8*Y**5 - 10*Y*(X**2+Y**2)**2) == 0))
# Vieta-type identity
checks.append(('vieta', expand((x+y)**5 - x**5 - y**5 - 5*x*y*(x+y)*(x**2+x*y+y**2)) == 0))
# E4 survivor over Q(sqrt5)
checks.append(('E4 sqrt5', zero_mod((t-s)**6 - (9+4*s)*(t+s)**6 + 500*(2+s)*(t+1)**3
               + 4*(2+s)*t**3*(t+5)**3, s, s**2-5)))
# K = 20 identity over Q(w), 3 w^4 + 125 = 0
P = lambda a, b: (a**5 + w*a**4*b - Rational(6, 5)*w**2*a**3*b**2 + Rational(18, 25)*w**3*a**2*b**3
                  - 3*a*b**4 + w/5*b**5)
k20 = Y*P(X, Y)**5 - Y*P(-X, Y)**5 - X*P(Y, X)**5 - X*P(Y, -X)**5
checks.append(('K=20 over Q((-125/3)^(1/4))', zero_mod(k20, w, 3*w**4+125)))
# the two known solutions
checks.append(('Kitamura', 2**5*17**6 + 7**11 + 2**5*3**6*7**8 == 3**7*13**7))
checks.append(('Cambie', 2**8*3**10*5**7 + 2**12*23**6 + 11**5*13**5 == 3**7*61**5))
for name, ok in checks:
    print('OK  ' if ok else 'FAIL', name)
assert all(ok for _, ok in checks)
