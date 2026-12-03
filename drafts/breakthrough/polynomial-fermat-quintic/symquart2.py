#!/home/user/sage-venv/bin/python
# Exact (over Q) solution of the system of symquart.py: u0u1 = a s^2 + b s t + c t^2, u2u3 = d s^2 + e s t + f t^2.
from sage.all import QQ, PolynomialRing
R = PolynomialRing(QQ, 'a,b,c,d,e,f'); a,b,c,d,e,f = R.gens()
T = PolynomialRing(R, 's,t'); s, t = T.gens()
p = a*s**2 + b*s*t + c*t**2; q = d*s**2 + e*s*t + f*t**2
Q5 = s**5 - 5*p*s**3 + 5*p**2*s + t**5 - 5*q*t**3 + 5*q**2*t
eqs = [Q5.monomial_coefficient(s**(5-k)*t**k) for k in range(6)]
for E in eqs: print(E)
I = R.ideal(eqs)
print('dim', I.dimension(), 'degree', I.vector_space_dimension())
Rl = PolynomialRing(QQ, 'b,c,d,a,f,e', order='lex'); Il = Rl.ideal([Rl(E) for E in eqs])
G = Il.groebner_basis()
for g in G: print('GB', g.factor() if g.nvariables() <= 2 else g)
