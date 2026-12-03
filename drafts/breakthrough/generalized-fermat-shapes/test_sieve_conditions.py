"""Check the three local conditions of sieve.py on real points: random A, B, x, y with rad(A) | x, rad(B) | y,
gcd(x, y) = gcd(x, B) = gcd(y, A) = 1; S = A x^4 + B y^4 = D w^2.  Map to P = (al u^2, al u v) on E_k and check:
p | A -> P + T0 in E_1;  p | B -> P in E_1;  odd p | D with p^2 | w (and p !| AB) -> 2P in E_1."""
import random, math
from sympy import factorint
import cypari2
pari = cypari2.Pari()
from fractions import Fraction as F
cnt = {'A': 0, 'B': 0, 'D': 0}
for _ in range(int(__import__("sys").argv[1]) if len(__import__("sys").argv) > 1 else 20000):
    A, B = random.randint(1, 40), random.randint(1, 40)
    if math.gcd(A, B) > 1 or any(e >= 4 for e in factorint(A * B).values()): continue
    x = math.prod(factorint(A)) * random.randint(1, 300); y = math.prod(factorint(B)) * random.randint(1, 300)
    if math.gcd(x, y) > 1 or math.gcd(x, B) > 1 or math.gcd(y, A) > 1: continue
    S = A * x**4 + B * y**4; D = math.prod(p for p, e in factorint(S).items() if e % 2); w = math.isqrt(S // D)
    if math.gcd(D, A * B) > 1: continue
    al, k = D * A, D * D * A * B; u = F(x, y); v = F(D * w, y * y)
    X, Y = al * u * u, al * u * v
    assert Y * Y == X**3 + k * X
    for kind, ps in (('A', factorint(A)), ('B', factorint(B)), ('D', factorint(D))):
        for p in ps:
            if kind == 'D' and (p == 2 or w % (p * p)): continue
            E = pari.ellinit([0, 0, 0, k, 0], pari(f'O({p}^60)'))
            Q = pari(f'[{X.numerator}/{X.denominator} + O({p}^60), {Y.numerator}/{Y.denominator} + O({p}^60)]')
            if kind == 'A': Q = pari.elladd(E, Q, pari(f'[0, O({p}^60)]'))
            if kind == 'D': Q = pari.ellmul(E, Q, 2)
            assert len(Q) == 1 or int(pari.valuation(Q[0], p)) < 0, (kind, A, B, D, x, y, p)
            cnt[kind] += 1
print('conditions verified on real points:', cnt)
