# brute force vs f1_search enumeration: all (X,Y), X<Y<=R, Y%16==0, X odd, gcd 1, M=X^2+Y^2 3-powerful (5: >=2)
import subprocess, sys, re
from math import gcd
from sympy import factorint
R = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
def mok(M): return all((e >= 2 if p == 5 else e >= 3) for p, e in factorint(M).items())
brute = {(X, Y) for Y in range(16, R+1, 16) for X in range(1, Y, 2) if gcd(X, Y) == 1 and mok(X*X+Y*Y)}
src = open('f1_search.py').read().split("print('candidates")[0]
g = {'__name__': 'x'}; sys.argv = ['f1', str(R)]; exec(src, g)
enum = {(X, Y) for X, Y in g['cand'] if gcd(X, Y) == 1 and mok(X*X+Y*Y)}
print(len(brute), len(enum), brute == enum, sorted(brute)[:10])
assert brute == enum
