from sage.all import QQ, NumberField, PolynomialRing, EllipticCurve
R = PolynomialRing(QQ,'x'); x = R.gen(); K = NumberField(x**2-x-1,'b'); b = K.gen()
E = EllipticCurve(K, [1-b, -b, -b, 0, 0]); print('j =', E.j_invariant(), 'disc', E.discriminant().factor())
print('cm?', E.has_cm())
