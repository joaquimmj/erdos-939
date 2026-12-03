from sage.all import QQ, NumberField, PolynomialRing, EllipticCurve, matrix, vector
R = PolynomialRing(QQ, 'z'); z = R.gen()
L = NumberField(z**2 - z - 1, 'p'); p = L.gen()
b = p
E = EllipticCurve(L, [1-b, -b, -b, 0, 0])
print('j =', E.j_invariant(), ' minpoly', E.j_invariant().minpoly(), 'CM?', E.has_cm())
print('disc', E.discriminant().factor())
rows = {1: (0, 0, 1, -1, 1), 2: (1, (b-3)/b, (-b+1)/b**2, 2/b**2, -1/b**3), 3: (1, (-b-2)/b, (b-1)/b, (b+1)/b**2, 1/b**2), 4: (1, (2*b-1)/b, -1/b, (b-2)/b, -1/b)}
A = matrix(L, [[1, 0, 0, 0, 0]] + [list(map(L, rows[k])) for k in (1, 2, 3, 4)])
print('rank at b=phi:', A.rank())
print('left kernel (relations among 1,f1,f2,f3,f4):'); 
for v in A.left_kernel().basis(): print('  ', v)
