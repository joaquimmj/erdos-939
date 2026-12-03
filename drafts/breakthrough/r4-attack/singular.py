"""Heuristic with the p-adic singular series for coprime a + b = c, all r-full (heuristic only).
pi_p(v) = p^(-v/r)/E_p (v = 0 or v >= r), E_p = 1 + p^(-1)/(1 - p^(-1/r)): law of v_p over r-full numbers.
Local factor sigma_p = sum over coprime valuation patterns of Haar(pattern) * prod_terms pi_p(v)/Haar_1(v)
 = w0^3 (1-1/p)(1-2/p) + 3 w0^2 (1-1/p)(1-pi0),  w0 = pi0/(1-1/p).
Expected count = (kappa/r)^3 * B(1/r,1/r)/2 * int c^(3/r-2) dc * prod_p sigma_p.  kappa measured from the exact list."""
import sys
from math import log
from mpmath import beta, mpf
from sympy import primerange
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import rpowerful
def sigma(r, P=10**6):
    s = 1.0
    for p in primerange(2, P):
        E = 1 + p**-1 / (1 - p**(-1 / r)); pi0 = 1 / E; w0 = pi0 / (1 - 1 / p)
        s *= w0**3 * (1 - 1 / p) * (1 - 2 / p) + 3 * w0**2 * (1 - 1 / p) * (1 - pi0)
    return s
def expected(r, k, c0, c1):
    B = float(beta(mpf(1) / r, mpf(1) / r)) / 2; e = 3 / r - 2
    integ = log(c1 / c0) if abs(e + 1) < 1e-12 else (c1**(e + 1) - c0**(e + 1)) / (e + 1)
    return (k / r)**3 * B * integ * sigma(r)
for r, X in ((3, 10**15), (4, 10**16), (5, 10**20)):
    k = len(rpowerful(r, X)) / X**(1 / r)
    print(f'r={r} kappa={k:.2f} sigma={sigma(r):.4f}')
    if r == 3:
        for c0, c1 in ((1e3, 1e10), (1e10, 1e18)): print(f'  E[r=3, c in [{c0:.0e},{c1:.0e}]] = {expected(r,k,c0,c1):.3f}')
        print('  observed: 2 with c < 1e18 (both in [1e3, 1e13])')
    if r == 4:
        for c0, c1 in ((1e3, 9e18), (9e18, 1e300)): print(f'  E[r=4, c in [{c0:.0e},{c1:.0e}]] = {expected(r,k,c0,c1):.5f}')
