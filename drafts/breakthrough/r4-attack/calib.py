"""Naive heuristic, calibrated on r = 3.  Model: r-powerful density rho(n) = (k/r) n^(1/r-1), k = N(x)/x^(1/r) measured at scale.
Expected coprime-free count of a+b=c (a<=b) with c in [c0, c1]:  (k/r)^3 * B(1/r,1/r)/2 * int c^(3/r-2) dc.
Coprimality factor P(gcd(a,b)=1) measured empirically on random pairs from the actual list.  Heuristic only."""
import sys, random
from math import gcd, log
from mpmath import beta, mpf
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import rpowerful
random.seed(1)
def model(r, k, c0, c1, cop):
    B = float(beta(mpf(1)/r, mpf(1)/r)) / 2
    e = 3 / r - 2
    integ = log(c1 / c0) if abs(e + 1) < 1e-12 else (c1**(e + 1) - c0**(e + 1)) / (e + 1)
    return (k / r)**3 * B * integ * cop
for r, X in ((3, 10**15), (4, 10**16)):
    L = rpowerful(r, X); k = len(L) / X**(1 / r)
    big = [n for n in L if n > X // 1000]
    cop = sum(gcd(random.choice(big), random.choice(big)) == 1 for _ in range(200000)) / 200000
    print(f'r={r}: N({X:.0e})={len(L)} kappa={k:.2f} P(coprime)={cop:.3f}')
    if r == 3:
        for c0, c1 in ((1e3, 1e10), (1e10, 1e18), (1e3, 1e18)):
            print(f'  expected r=3 solutions c in [{c0:.0e},{c1:.0e}]: {model(r, k, c0, c1, cop):.2f}')
        print('  observed (complete ABC@Home list, c<1e18): 2 (c=7.8e8, c=3.5e12)')
    else:
        for c0, c1 in ((1e3, 9e18), (9e18, 1e30), (9e18, 1e300)):
            print(f'  expected r=4 solutions c in [{c0:.0e},{c1:.0e}]: {model(r, k, c0, c1, cop):.4f}')
