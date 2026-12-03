"""Self-check of gf_r4: (1) every point of A x^4 + B y^4 = C z^4 with small x, y (no radical condition) lies on a triple whose
three quotients all have positive rank (or kk = 4), i.e. the 'E' criterion never fires on a curve with a point;
(2) local_ok agrees with naive enumeration of (x, y, z) mod M."""
import math, random, gf_r4 as G
from gf_r4 import pari
bad = n = 0
for x in range(1, 9):
    for y in range(1, 9):
        if math.gcd(x, y) > 1: continue
        for A in range(1, 8):
            for B in range(1, 8):
                if not (G.fpf(A) and G.fpf(B)) or math.gcd(A, B) > 1: continue
                S = A * x**4 + B * y**4; C = G.fourth_free(S)
                if math.gcd(C, A * B) > 1: continue
                n += 1
                ks = [G.core(C)**2*A*B, -G.core(B)**2*A*C, -G.core(A)**2*B*C]
                for k in ks:
                    kk = G.fourth_free(k); res = G.rank0(kk)[0]
                    if res and kk != 4: bad += 1; print('BAD', A, B, C, x, y, k)
print('points', n, 'bad', bad); assert bad == 0
for _ in range(400):
    p = random.choice([2, 3, 5, 7, 13, 17]); M = 32 if p == 2 else p
    c = [random.randint(1, 60) * random.choice([1, -1]) for _ in range(3)]
    naive = any(sum(ci * v**4 for ci, v in zip(c, xs)) % M == 0 and sum(v % p == 0 for v in xs) <= 1
                and all(v % p == 0 for ci, v in zip(c, xs) if ci % p == 0)
                for xs in ((a, b, d) for a in range(M) for b in range(M) for d in range(M)))
    if any(ci % p == 0 for ci in c) and sum(ci % p == 0 for ci in c) > 1: continue
    assert naive == G.local_ok(tuple(c), p), (c, p)
print('local ok')
