"""control: Thue enumeration (gcd filter off) == brute force over x, y <= 60 for small B, C, a (all solutions here have x,y small)."""
import cypari2
from thue_r4 import kernels, four_powerful, pari
from math import gcd
K, A = kernels(10**4), four_powerful(10**5); As = set(A)
for i, B in enumerate(K):
    for C in K[i:]:
        if gcd(B, C) > 1: continue
        T = pari.thueinit(pari(f'{C}*x^4-{B}'), 1)
        th = {(abs(int(x)), abs(int(y)), s) for a in A for s in (1, -1) for x, y in pari.thue(T, s * a)}
        th = {t for t in th if t[0] and t[1]}
        bf = {(x, y, s) for x in range(1, 61) for y in range(1, 61) for s in (1, -1) if s * (C * x**4 - B * y**4) in As}
        assert bf <= th, (B, C, bf - th)
        assert all(x <= 60 and y <= 60 for x, y, s in th), (B, C, th)
        if th: print(B, C, sorted(th))
print('control OK')
