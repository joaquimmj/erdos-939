"""The conic C = {x+y+z+w = 0, x^2+y^2+z^2+xy+yz+zx = 0} lies on the Fermat quintic (x^5+y^5+z^5-(x+y+z)^5 =
-5(x+y)(y+z)(z+x)(x^2+...)).  Parametrised so that a zero of x goes to t=0 and a zero of y to t=infinity, it is a
four-term Price-type identity with K = 6 non-free root incidences, structure ((0,),(1,),(2,3),(4,5)), d = 10,
pattern ((0,(5,)),(5,(5,)),(0,(5,5)),(0,(5,5))) up to the order of terms.  Exact check over Q(omega)."""
from sage.all import QQ, NumberField, PolynomialRing, polygen, Conic
X = polygen(QQ); K = NumberField(X**2 + X + 1, 'w'); w = K.gen()
R = PolynomialRing(K, 'x,y,z'); x, y, z = R.gens()
q = x**2 + y**2 + z**2 + x*y + y*z + z*x
C = Conic(K, q)
P0 = [0, 1, w]; Pinf = [1, 0, w]
assert q(*P0) == 0 and q(*Pinf) == 0
par, _ = C.parametrization(point=P0)          # (u:v) -> point
S = PolynomialRing(K, 'u,v'); u, v = S.gens()
F = [f(u, v) for f in par]
# find parameter values of P0 and Pinf and move them to t = 0, infinity
T = PolynomialRing(K, 't'); t = T.gen()
def roots_of(i):
    g = F[i](t, 1); return g.roots()
cands0 = [r for r, _ in roots_of(0)]; candI = [r for r, _ in roots_of(1)]
print('x roots', cands0, ' y roots', candI, ' deg x,y in u', [f.degree(u) for f in F[:2]])
r0 = [r for r in cands0 if all(F[k](r, 1) * P0[0] - 0 == 0 for k in [0])]
# Moebius t -> (r0 + rI*s)/(1+s) sends s=0 to r0, s=inf to rI
a0, aI = cands0[0], candI[0]
s = polygen(K, 's')
G = [f(a0 + aI*s, 1 + s) for f in F]
x_, y_, z_ = G; w_ = -(x_ + y_ + z_)
tot = x_**5 + y_**5 + z_**5 + w_**5
print('sum of fifth powers == 0:', tot == 0)
for name, g in zip('xyzw', [x_, y_, z_, w_]): print(name, g.factor())
