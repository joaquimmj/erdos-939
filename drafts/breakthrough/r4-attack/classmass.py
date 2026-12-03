"""Share of 4-powerful numbers (asymptotically, any size) whose fourth-power-free part is <= K.
n = A' * rad(A')^4 * m^4 (m free): count up to X ~ c (X / (A' rad(A')^4))^(1/4), so weight w(A') = A'^(-1/4) / rad(A'),
total = prod_p (1 + (p^-1/4 + p^-1/2 + p^-3/4)/p) (ignores the gcd(m, A') = anything subtleties: same in numerator and
denominator up to bounded local factors; heuristic share only).  Checked against the exact list up to 1e16."""
import sys
from sympy import primerange, factorint
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import rpowerful
tot = 1.0
for p in primerange(2, 10**7): tot *= 1 + (p**-0.25 + p**-0.5 + p**-0.75) / p
def w(a):
    f = factorint(a)
    if any(e >= 4 for e in f.values()): return 0
    rad = 1
    for p in f: rad *= p
    return a**-0.25 / rad
for K in (30, 100, 300, 1000):
    s = sum(w(a) for a in range(1, K + 1)); print(f'K={K}: asymptotic share of 4-powerful numbers with 4th-power-free part <= K: {s/tot:.3f}')
L = rpowerful(4, 10**16)
def ffp(n):
    r = 1
    for p, e in factorint(n).items(): r *= p**(e % 4)
    return r
for K in (30, 100):
    print(f'exact share among 4-powerful <= 1e16 (sample of every 7th): K={K}:', round(sum(ffp(n) <= K for n in L[::7]) / len(L[::7]), 3))
