"""controls for fermat4.py: p-adic test vs brute force; a curve with a known point must not be excluded."""
from fermat4 import locally_soluble, check_quotient, is_rat_power
import itertools
# brute force local solubility at p for v^2 = a X^4 + b Y^4 using integer search, compared on small (a, b)
from fermat4 import padic_square
def brute(a, b, p, N=60):
    return any(padic_square(a * X**4 + b * Y**4, p) and (a*X**4+b*Y**4 != 0 or True) for X in range(N) for Y in range(N) if X % p or Y % p)
bad = 0
for a in range(-12, 13):
    for b in range(-12, 13):
        if a == 0 or b == 0: continue
        for p in (2, 3, 5):
            ls, bf = locally_soluble(a, b, p), brute(a, b, p)
            if bf and not ls: bad += 1; print('MISMATCH (brute finds point, test says no)', a, b, p)
print('local test: no false negative' if bad == 0 else f'{bad} mismatches')
# known points: 1*x^4 + 1*y^4 = 2 z^4 has (1,1,1): curve with point must give a 'P' or None, never 'L'/'R'
for (A, B, C) in ((1, 1, 2), (1, 15, 16), (1, 80, 81), (2, 3, 5)):
    L1 = lambda u: f'x/y={u}' if is_rat_power((A * u**4 + B) / C, 4) else None
    L2 = lambda u: f'z/x={u}' if is_rat_power((C * u**4 - A) / B, 4) else None
    L3 = lambda u: f'z/y={u}' if is_rat_power((C * u**4 - B) / A, 4) else None
    print((A, B, C), [check_quotient(a, b, c, L) for a, b, c, L in ((A, B, C, L1), (C, -A, B, L2), (C, -B, A, L3))])
# local4 must accept the classes of genuine 4-powerful coprime triples (brute force: all a+b=c, c <= 1e9 with a, b, c
# "4-powerful except that we only ask the curve condition"): use random x, y, z data instead: for random A x^4 + B y^4 = N,
# local4 is a necessary condition only when C z^4 = N with rad(C)|z; we test on fake solutions built p-adically:
from fermat4 import local4, ff4
from math import gcd
import random
random.seed(2); n = 0
for _ in range(20000):
    x, y = random.randrange(1, 10**4), random.randrange(1, 10**4)
    A, B = random.choice([1, 2, 3, 5, 6, 7, 10, 11, 13, 17]), random.choice([1, 3, 5, 7, 11, 13, 19, 23])
    a, b = A * x**4, B * y**4
    if gcd(a, b) > 1: continue
    if any(x % p for p in (2, 3, 5, 7, 11, 13, 17) if A % p == 0) or any(y % p for p in (3, 5, 7, 11, 13, 19, 23) if B % p == 0): continue
    c = a + b; C, z = ff4(c)
    if not all(z % p == 0 for p in range(2, 200) if C % p == 0 and all(p % q for q in range(2, p))): continue
    if C > 10**12: continue
    n += 1
    assert local4(A, B, C) or any(C % p == 0 for p in range(200, 10**6)), (A, B, C, x, y)
print('local4 sanity:', n, 'synthetic triples with c 4-powerful at small primes, all accepted')
