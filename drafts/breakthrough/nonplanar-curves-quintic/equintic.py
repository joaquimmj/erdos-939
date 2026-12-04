#!/home/user/sage-venv/bin/python
# Exact check over Q(sqrt5): the fibre lam=1 of the genus-6 pencil (pencil10.py) splits as E+ u E-, two smooth curves
# of degree 5 and arithmetic genus 1 (elliptic quintics) on the Fermat quintic, conjugate over Q(sqrt5).
# Equations lifted from the mod-31 decomposition (fiber.py 1 31): coefficient 12 = root of x^2 + x - 1 mod 31.
from sage.all import QQ, NumberField, PolynomialRing, matrix, var
x = PolynomialRing(QQ, 'x').gen(); K = NumberField(x**2 + x - 1, 'phi'); phi = K.gen()
R = PolynomialRing(K, 'u0,u1,u2,u3'); u0,u1,u2,u3 = U = R.gens()
F = sum(u**5 for u in U); G = u0*u1**2 + u0**2*u2 + u2**2*u3 + u1*u3**2
c = phi; d = -1 - phi      # second root
for (a, tag) in ((c, 'E+'), (d, 'E-')):
    e = -1 - a
    I = R.ideal([G, u1**2*u2 + u0*u2**2 + a*(u0*u1*u3 + u3**3), u1**3 + u0*u1*u2 - a*(u0**2*u3 + u2*u3**2),
                 u0**2*u1 + e*(u2**3 + u1*u2*u3) + u0*u3**2, u0**3 - e*(u1*u2**2 + u1**2*u3) + u0*u2*u3]).saturation(R.ideal(U))[0]
    print(tag, 'hilbert', I.hilbert_polynomial(), ' F in I:', F in I, ' prime:', I.is_prime())
    J = matrix(R, [[g.derivative(u) for u in U] for g in I.gens()])
    Sg = (I + R.ideal(J.minors(2))).saturation(R.ideal(U))[0]
    print('   singular locus dim (-1 = smooth):', Sg.dimension() - 1)
    print('   gens:', I.gens())
