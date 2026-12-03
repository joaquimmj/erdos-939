"""Broader soundness check of mwsieve.try_quotient: take genuine primitive points of A x^4 + B y^4 = C z^4 (small x, y;
A, B, C fourth-power-free pairwise coprime, A <= B, C <= 2000); for each of the three quotients whose congruence
conditions the point satisfies (p | a => p | numerator(u), p | b => p | denominator(u)), the sieve must NOT return EMPTY."""
import sys, random; sys.path.insert(0, '.')
from mwsieve import try_quotient
from fermat4 import ff4
from math import gcd
from sympy import primefactors
random.seed(5)
tests = []
for x in range(1, 13):
    for y in range(1, 13):
        if gcd(x, y) > 1: continue
        for A in range(1, 40):
            for B in range(A, 40):
                if gcd(A, B) > 1 or ff4(A)[1] > 1 or ff4(B)[1] > 1: continue
                s = A * x**4 + B * y**4; C, z = ff4(s)
                if C > 2000 or gcd(C, A * B) > 1: continue
                for q, num, den in (((A, B, C), x, y), ((C, -A, B), z, x), ((C, -B, A), z, y)):
                    a, b, _ = q
                    if all(num % p == 0 for p in primefactors(abs(a))) and all(den % p == 0 for p in primefactors(abs(b))) and (abs(a) > 1 or abs(b) > 1):
                        tests.append((q, (x, y, z)))
random.shuffle(tests); tests = tests[:40]
bad = 0
for q, pt in tests:
    res = try_quotient(*q, nprimes=int(sys.argv[1]) if len(sys.argv) > 1 else 60)
    print(q, pt, res[:60], flush=True)
    if res == 'EMPTY': bad += 1; print('UNSOUND', q, pt)
print('tests', len(tests), 'unsound', bad)
