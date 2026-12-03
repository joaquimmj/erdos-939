"""Family F (r=5):  (Y-X)^5 + (X+Y)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2   (exact identity, checked with sympy).
Need 0<X<Y, gcd(X,Y)=1 and e = 10 Y (X^2+Y^2)^2 5-powerful.  Brute force over all X for small Y (reference
implementation for testing the fast enumerator famF.py).  usage: python3 famF_brute.py Ymax"""
import sys
from math import gcd
from sympy import factorint

def is5pow(n):
    return all(v >= 5 for v in factorint(n).values())

def admissibleY(Y):   # 10*Y*(odd coprime stuff)^2: 2-part and primes of Y must reach exponent 5 (5 may come from n)
    f = factorint(10 * Y)
    return all(v >= 5 for p, v in f.items() if p != 5) and (f.get(5, 0) in (1,) or f.get(5, 0) >= 5)

def brute(Ymax):
    out = []
    for Y in range(2, Ymax + 1):
        if not admissibleY(Y): continue
        for X in range(1, Y):
            if gcd(X, Y) == 1 and is5pow(10 * Y * (X*X + Y*Y)**2): out.append((X, Y))
    return out

if __name__ == '__main__':
    for X, Y in brute(int(float(sys.argv[1]))): print(X, Y)
