"""exact symbolic checks of the identities quoted in NOTES.md (sympy expand to 0)"""
from sympy import symbols, expand, sqrt
x, y, z, X, Y = symbols('x y z X Y')
checks = {
 'vieta3': (x+y)**5 - x**5 - y**5 - 5*x*y*(x+y)*(x**2+x*y+y**2),
 'vieta4': (x+y+z)**5 - x**5 - y**5 - z**5 - 5*(x+y)*(y+z)*(z+x)*(x**2+y**2+z**2+x*y+y*z+z*x),
 'sqrt5':  5*sqrt(5)*Y*((X+Y)**5 + (X-Y)**5) - X*((X+sqrt(5)*Y)**5 - (X-sqrt(5)*Y)**5),
}
for k, v in checks.items():
    r = expand(v); assert r == 0, (k, r); print(k, 'expands to 0')
