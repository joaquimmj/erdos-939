"""heuristic expected number of coprime r=4 solutions a+b=c with c > X, model N(x) ~ kappa x^(1/4) (density N'(n) = kappa/4 n^(-3/4)):
E(c > X) = (kappa/4)^3 * I * 4 X^(-1/4), I = int_0^(1/2) u^(-3/4) (1-u)^(-3/4) du = B(1/4,1/4)/2 (no coprimality/local factors)."""
from mpmath import beta, mpf
import sys; sys.path.insert(0, '.')
from thue_r4 import four_powerful
I = beta(mpf(1)/4, mpf(1)/4) / 2
for X in [1e12, 1e15]:
    n = len(four_powerful(int(X))); print(f'N({X:.0e}) = {n}, kappa_eff = {n / X**0.25:.2f}')
for kappa in (6, 8):
    for X in (9e18, 1e30):
        print(f'kappa={kappa} X={X:.0e}: E(c>X) ~ {(kappa/4)**3 * I * 4 * X**-0.25:.2e}')
