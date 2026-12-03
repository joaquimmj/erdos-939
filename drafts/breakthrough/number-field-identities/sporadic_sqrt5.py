"""Points t in Qbar where all four terms of the sqrt5 identity
   T1 = 5s Y(X+Y)^5, T2 = 5s Y(X-Y)^5, T3 = -X(X+sY)^5, T4 = X(X-sY)^5  (s = sqrt5, sum = 0)
have rational ratios (u = T1/T2, v = T3/T4, w = T1/T3 in Q). Only such t can give a rational 3+1 relation.
Method: F(u,v) = Res_t(u(t-1)^5-(t+1)^5, v(t-s)^5-(t+s)^5) = F0 + s F1; rational (u,v) need F0 = F1 = 0."""
from sage.all import QQ, PolynomialRing, NumberField, var
R = PolynomialRing(QQ, 'x'); x = R.gen()
K = NumberField(x**2 - 5, 's'); s = K.gen()
P = PolynomialRing(K, 'u,v,t'); u, v, t = P.gens()
F = (u*(t-1)**5 - (t+1)**5).resultant(v*(t-s)**5 - (t+s)**5, t)
F0 = sum(c[0]*m for c, m in zip(F.coefficients(), F.monomials()))
F1 = sum(c[1]*m for c, m in zip(F.coefficients(), F.monomials()))
Q2 = PolynomialRing(QQ, 'u,v'); F0 = Q2(str(F0).replace('t', '0')); F1 = Q2(str(F1).replace('t', '0'))
I = Q2.ideal([F0, F1])
print('dim', I.dimension())
for sol in I.variety():
    print('rational (u,v) =', sol)
