#!/home/user/sage-venv/bin/python
# Exact check of the elliptic quartics of the symmetric ansatz over Q(sqrt5) (values from ellquart_exact.py):
# both sign choices of sqrt5.  C: u0u1 = p(s,t), u2u3 = q(s,t).  C -> P^1, (s:t), is a (Z/2)^2-cover branched where
# D1 = s^2 - 4p or D2 = t^2 - 4q vanish: if D1, D2 are squarefree and coprime, C is a smooth irreducible curve of genus 1.
from sage.all import QQ, PolynomialRing, NumberField, AA
x = PolynomialRing(QQ, 'x').gen()
L = NumberField(x**2 - 5, 'r', embedding=__import__('sage.all').all.RR(2.236)); r = L.gen()
for sg in (1, -1):
    rr = sg*r
    a, b, c, d, e, f = 1/QQ(2) + rr/10, -rr/5, rr/5, -rr/5, rr/5, 1/QQ(2) - rr/10
    T = PolynomialRing(L, 's,t'); s, t = T.gens()
    p = a*s**2 + b*s*t + c*t**2; q = d*s**2 + e*s*t + f*t**2
    Q5 = s**5 - 5*p*s**3 + 5*p**2*s + t**5 - 5*q*t**3 + 5*q**2*t
    D1 = s**2 - 4*p; D2 = t**2 - 4*q
    print('sqrt5 sign', sg, ' Q5 == 0:', Q5 == 0, ' D1 =', D1.factor(), ' D2 =', D2.factor(), ' gcd:', D1.gcd(D2))
    # real points: need (s,t) real with D1 >= 0 and D2 >= 0 (u0,u1 and u2,u3 real)
    import numpy as np
    ok = 0
    for th in np.linspace(0, np.pi, 20001):
        S_, T_ = float(np.cos(th)), float(np.sin(th))
        v1 = float(D1.change_ring(__import__('sage.all').all.RDF)(S_, T_)); v2 = float(D2.change_ring(__import__('sage.all').all.RDF)(S_, T_))
        if v1 >= 0 and v2 >= 0: ok += 1
    print('   real (s,t) directions with D1>=0, D2>=0:', ok, 'of 20001')
S = PolynomialRing(QQ, 'u0,u1,u2,u3'); 
