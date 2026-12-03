#!/home/user/sage-venv/bin/python
# Exact elliptic quartic on the Fermat quintic from the symmetric ansatz (symquart2.py), over Q(sqrt5):
#   C: u0 u1 = a s^2 + b s t + c t^2,  u2 u3 = d s^2 + e s t + f t^2,  s = u0+u1, t = u2+u3.
# Checks: F in the ideal of C (exact), C is a prime ideal of degree 4, arithmetic genus 1 (Hilbert poly 4t), smooth
# (geometric genus 1), and whether it has real points.
from sage.all import QQ, PolynomialRing, NumberField, var
x = PolynomialRing(QQ, 'x').gen()
L = NumberField(x**2 - 5, 'r'); r = L.gen()
R = PolynomialRing(L, 'a,b,c,d,e,f', order='lex'); a,b,c,d,e,f = R.gens()
T = PolynomialRing(R, 's,t'); s, t = T.gens()
p = a*s**2 + b*s*t + c*t**2; q = d*s**2 + e*s*t + f*t**2
Q5 = s**5 - 5*p*s**3 + 5*p**2*s + t**5 - 5*q*t**3 + 5*q**2*t
eqs = [Q5.monomial_coefficient(s**(5-k)*t**k) for k in range(6)] + [5*e**2 - 1, e - 1/r]
sols = R.ideal(eqs).variety()
print(len(sols), 'solutions with e = 1/sqrt5')
S = PolynomialRing(L, 'u0,u1,u2,u3'); u0,u1,u2,u3 = S.gens()
for sol in sols:
    ss, tt = u0+u1, u2+u3
    A = u0*u1 - (sol[a]*ss**2 + sol[b]*ss*tt + sol[c]*tt**2)
    B = u2*u3 - (sol[d]*ss**2 + sol[e]*ss*tt + sol[f]*tt**2)
    I = S.ideal([A, B]); Fe = u0**5+u1**5+u2**5+u3**5
    print({str(k): v for k, v in sol.items()})
    print('  F in I:', Fe in I, ' prime:', I.is_prime(), ' Hilbert poly:', I.hilbert_polynomial(),
          ' singular locus dim:', (I + S.ideal(I.gens() and __import__('sage.all').all.jacobian(I.gens(), S.gens()).minors(2))).dimension())
