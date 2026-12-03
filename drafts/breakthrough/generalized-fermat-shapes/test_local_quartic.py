"""Soundness of run_quartic.local_ok on real points: for random A, B, x, y with rad(A) | x, rad(B) | y, gcd(x, y) = 1, put
S = A x^4 + B y^4 = D w^2 (D squarefree). At every p | 2ABD where the r = 4 constraints hold locally (p | D => p^2 | w,
p = 2 !| D => w odd or 4 | w), local_ok(A, B, D, p) must be True."""
import random, math
from sympy import factorint
import run_quartic as Q
n = 0
for _ in range(3000):
    A, B = random.randint(1, 60), random.randint(1, 60)
    if math.gcd(A, B) > 1 or not (Q.R.fpf(A) and Q.R.fpf(B)): continue
    ra = math.prod(factorint(A)); rb = math.prod(factorint(B))
    x, y = ra * random.randint(1, 50), rb * random.randint(1, 50)
    if math.gcd(x, y) > 1 or math.gcd(x, B) > 1 or math.gcd(y, A) > 1: continue
    S = A * x**4 + B * y**4; D = math.prod(p for p, e in factorint(S).items() if e % 2); w = math.isqrt(S // D)
    assert D * w * w == S
    if math.gcd(D, A * B) > 1: continue
    for p in set([2]) | set(factorint(A * B * D)):
        if D % p == 0 and w % (p * p): continue
        if p == 2 and D % 2 == 0 and w % 4: continue
        n += 1
        assert Q.local_ok(A, B, D, p), (A, B, D, x, y, p)
print('checked', n, 'OK')
