"""Heuristic expected number of primitive solutions x<=y<=z, gcd(x,y,z)=1, of x^5+y^5+z^5 = w with w 5-powerful, z > Z0.
E(z>Z0) = (C5/5) * L * (1/zeta(3)) * I / Z0, I = int_{0<=x<=y<=1} (1+x^5+y^5)^(-4/5).  Local factor L exact at p=5 (mod 5^6),
Hensel (smooth Fermat curve) at other p."""
import numpy as np
from sympy import primerange
from math import log
from scipy import integrate
def C5(B=10**7):
    s = 0.0
    for p in primerange(2, B): s += log(1 - 1/p) + log(1 + (1/p)/(1 - p**-0.2))
    return np.exp(s)
def local_p(p):
    if p == 5:
        M = 5**6; c = np.zeros(M, dtype=np.int64)
        for x in range(M): c[pow(x, 5, M)] += 1
        c0 = np.zeros(M, dtype=np.int64)              # x divisible by 5
        for x in range(0, M, 5): c0[pow(x, 5, M)] += 1
        def conv(a, b):
            out = np.zeros(M, dtype=object); nz = np.nonzero(a)[0]
            out = np.zeros(M, dtype=np.int64)
            for i in nz: out += a[i] * np.roll(b, i)
            return out
        allp = conv(conv(c, c), c); bad = conv(conv(c0, c0), c0)
        good = allp - bad; tot = good.sum()
        P0 = good[np.arange(M) % 5 != 0].sum() / tot; P5 = good[0] / tot   # v5(w)=0 ; v5(w)>=6 approx >=5 below
        P5 = good[np.arange(M) % 5**5 == 0].sum() / tot
        return (P0 + P5) / (1 - 1/p + p**-5)
    f = np.zeros(p, dtype=np.int64)
    for x in range(p): f[pow(x, 5, p)] += 1
    f2 = np.array([sum(f[i]*f[(k-i) % p] for i in range(p)) for k in range(p)]) if p < 400 else None
    if f2 is None:
        f2 = np.rint(np.real(np.fft.ifft(np.fft.fft(f)**2))).astype(np.int64)
    N = sum(f2[k]*f[(-k) % p] for k in range(p)) - 1
    d = N / (p**3 - 1)
    return (1 - d + d * p**-4) / (1 - 1/p + p**-5)
if __name__ == '__main__':
    c5 = C5(); print('C5 =', c5)
    L = 1.0
    for p in primerange(2, 3000): L *= local_p(p)
    print('L =', L, ' L5 =', local_p(5), ' L11 =', local_p(11), ' L31 =', local_p(31))
    I = integrate.dblquad(lambda x, y: (1 + x**5 + y**5)**-0.8, 0, 1, 0, lambda y: y)[0]
    z3 = 1.2020569031595942
    K = c5/5 * L / z3 * I
    print('I =', I, ' E(z>Z0) = %.4g / Z0' % K)
    for Z0 in (19850, 10**5, 10**6): print('Z0=%d expected %.3g' % (Z0, K/Z0))
