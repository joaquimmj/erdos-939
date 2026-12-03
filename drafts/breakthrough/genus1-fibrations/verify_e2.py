# exact check of the (3,3,3,3)-profile identity found at K=3 (non-rational: conjugate roots (5 +- sqrt5)/4)
from sage.all import *
K = QuadraticField(5, 's'); s = K.gen(); R = PolynomialRing(K, 't'); t = R.gen()
w = 3125*s/2
l4 = (32*w - 100000)/390625; l3 = (-32*w - 100000)/390625; l2 = -l3 - l4
r1 = (15625 - 2*w)/12500; r2 = (15625 + 2*w)/12500
F = (t-1)**3 + l2*t**3*(t-QQ(5)/4)**3 + l3*(t-r1)**6 + l4*(t-r2)**6
print('identity exact zero:', F == 0, ' l2 =', l2, ' l3 =', l3, ' r1 =', r1)
