"""Conics with high contact at a point of the Fermat quintic curve X: x^5 + y^5 + 1 = 0 (affine chart z = 1).
Along X, d/dx acts as the derivation D: x -> 1, y -> -x^4/y^4 (y != 0). Taylor coefficients of a function g along X at
P = (x0, y0): D^n g / n!. A conic q = sum c_j m_j has contact >= m at P iff sum_j c_j D^n m_j / n! = 0 for n < m.
det(M_6) = 0 (6x6) <=> some nonzero conic has contact >= 6. Exact over Q in Q[x, y, iy]/(f, y*iy - 1).
Points with y = 0 are the images of points with x = 0 under x <-> y, so the chart misses nothing up to symmetry."""
from sage.all import QQ, PolynomialRing, matrix, factorial
R = PolynomialRing(QQ, 'x,y,iy', order='degrevlex'); x, y, iy = R.gens()
J = R.ideal([x**5 + y**5 + 1, y * iy - 1])
def red(g): return J.reduce(g)
def D(g):
    return red(g.derivative(x) + g.derivative(y) * (-x**4 * iy**4) + g.derivative(iy) * (x**4 * iy**6))
mons = [x**2, x*y, y**2, x, y, R(1)]
NMAX = 11
rows = []
cur = [R(m) for m in mons]
for n in range(NMAX):
    rows.append([c / factorial(n) for c in cur])
    cur = [D(c) for c in cur]
M6 = matrix(R, rows[:6])
det6 = red(M6.det())
I = R.ideal([det6]) + J
print('dim', I.dimension(), 'vdim', I.vector_space_dimension(), flush=True)
for P in I.minimal_associated_primes():
    print('PRIME', P.gens(), 'vdim', P.vector_space_dimension(), flush=True)
