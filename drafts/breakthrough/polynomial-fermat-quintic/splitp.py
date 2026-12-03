#!/home/user/sage-venv/bin/python
# find primes p = 1 mod 10 at which all eliminant factors of a cached pencil split completely
import sys, glob
from sage.all import load, GF, PolynomialRing, primes
for c in glob.glob('pencil_cache_*.sobj'):
    sing = load(c)
    fs = set(f.univariate_polynomial() for s in sing if s[0]=='chart' for e in s[3] for f,m in e if f.degree()>0)
    good = []
    for p in primes(11, 3000):
        if p % 10 != 1: continue
        Fp = GF(p); zp = [a for a in Fp if a != 0 and a.multiplicative_order() == 10][0]
        ok = True
        for f in fs:
            try: fp = PolynomialRing(Fp,'L')([Fp(cc.polynomial().change_ring(Fp)(zp)) for cc in f.list()])
            except ZeroDivisionError: ok = False; break
            if fp.degree() != f.degree() or not all(g.degree()==1 for g,m in fp.factor()) or not fp.is_squarefree(): ok=False; break
        if ok: good.append(p)
        if len(good) >= 3: break
    print(c, [f.degree() for f in fs], good)
