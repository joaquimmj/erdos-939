# r=4 analogue: rank(Q^2) <= 2 iff det(catalecticant 3x3) = 0.  Q = a X^2 + b X Y + d Y^2.
from sympy import symbols, expand, Poly, Matrix, binomial, factor
X, Y, a, b, d = symbols('X Y a b d')
f = expand((a*X**2 + b*X*Y + d*Y**2)**2); P = Poly(f, X, Y)
m = [P.coeff_monomial(X**(4-k)*Y**k)/binomial(4, k) for k in range(5)]
print('det Q^2 :', factor(Matrix(3, 3, lambda i, j: m[i+j]).det()))
# also L^2 Q (r=4 shape with L 2-powerful, Q norm form)
f = expand(Y**2*(a*X**2 + b*X*Y + d*Y**2)); P = Poly(f, X, Y)
m = [P.coeff_monomial(X**(4-k)*Y**k)/binomial(4, k) for k in range(5)]
print('det Y^2 Q:', factor(Matrix(3, 3, lambda i, j: m[i+j]).det()))
