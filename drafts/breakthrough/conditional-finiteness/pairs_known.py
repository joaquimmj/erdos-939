"""Prop B quantities for the two known r=5 solutions (Kitamura, Cambie): for each pair {x,y} of summands, z the third,
exponents log(x+y)/log e, log gcd(x,y)/log e, log rad(gcd(z,e))/log e. Under abc, all but finitely many solutions have
log(x+y)/log e >= 3/5 - d + (4/5) log g/log e + log rad h/log e  (Prop B in NOTES.md)."""
from math import gcd, log
from sympy import primefactors
from itertools import combinations
S = {'Kitamura': ([2**5*17**6, 7**11, 2**5*3**6*7**8], 3**7*13**7),
     'Cambie': ([2**8*3**10*5**7, 2**12*23**6, 11**5*13**5], 3**7*61**5)}
for name, (t, e) in S.items():
    assert sum(t) == e
    for i, j in combinations(range(3), 2):
        x, y = t[i], t[j]; z = t[3 - i - j]; g = gcd(x, y); h = gcd(z, e)
        rh = 1
        for p in primefactors(h): rh *= p
        L = log(e)
        print(f'{name}: pair ({i},{j}): log(x+y)/log e = {log(x+y)/L:.3f}, log g/log e = {log(g)/L:.3f}, '
              f'log rad h/log e = {log(rh)/L:.3f}, abc-slack = {log(x+y)/L - 0.6 - 0.8*log(g)/L - log(rh)/L:+.3f}')
