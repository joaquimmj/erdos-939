# Sylvester: the rank-3 Waring decomposition of a binary quintic f = sum c_i (x_i X + y_i Y)^5 is read off the
# kernel of the 3x4 catalecticant.  Check: f = Y (X^2 + b X Y + d Y^2)^2 (general Q, linear factor Y).
from sympy import symbols, expand, Poly, Matrix, binomial, factor, simplify
X, Y, b, d, s, t = symbols('X Y b d s t')
f = expand(Y*(X**2 + b*X*Y + d*Y**2)**2)
P = Poly(f, X, Y)
m = [P.coeff_monomial(X**(5-k)*Y**k)/binomial(5, k) for k in range(6)]
C = Matrix(3, 4, lambda i, j: m[i+j])
ker = C.nullspace()
print('kernel dim', len(ker))
k = ker[0]
# apolar cubic g(s,t) = sum k_j s^(3-j) t^j ; its roots (s:t) give the linear forms of the decomposition
g = sum(k[j]*s**(3-j)*t**j for j in range(4))
print('apolar cubic:', factor(simplify(g*(1))))
