"""End-to-end soundness of sieve.sieve: build triples (A, B, D) that carry a point satisfying every condition the sieve
uses (rad(A) | x, rad(B) | y, p^2 | w for odd p | D, coprimality); sieve must never answer SIEVED on them."""
import random, math, collections
from sympy import factorint
import sieve as S
random.seed(1)
cases = set()
while len(cases) < 60:
    A, B = random.randint(1, 30), random.randint(1, 30)
    if math.gcd(A, B) > 1 or any(e >= 4 for e in factorint(A * B).values()): continue
    x = math.prod(factorint(A)) * random.randint(1, 60); y = math.prod(factorint(B)) * random.randint(1, 60)
    if math.gcd(x, y) > 1 or math.gcd(x, B) > 1 or math.gcd(y, A) > 1: continue
    s = A * x**4 + B * y**4; f = factorint(s); D = math.prod(p for p, e in f.items() if e % 2); w = math.isqrt(s // D)
    if math.gcd(D, A * B) > 1 or D > 10**4: continue
    if any(w % (p * p) for p in factorint(D) if p != 2): continue
    cases.add((A, B, D))
res = collections.Counter()
for c in sorted(cases):
    r = S.sieve(*c); res[r] += 1
    assert r != 'SIEVED', c
print(len(cases), res)
