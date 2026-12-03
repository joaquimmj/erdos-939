# Independent soundness test of r4-attack/mwsieve.try_quotient: genuine points of A x^4+B y^4=C z^4 with
# larger x,y than the author's test (x,y in 5..40) and quotient congruence conditions satisfied; sieve must not say EMPTY.
import sys, random; sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/r4-attack')
from mwsieve import try_quotient
from fermat4 import ff4
from math import gcd
from sympy import primefactors
random.seed(int(sys.argv[1]))
tests = []
for x in range(1, 41):
    for y in range(1, 41):
        if gcd(x, y) > 1 or max(x, y) < 5: continue
        for A in range(1, 60):
            for B in range(1, 60):
                if gcd(A, B) > 1 or ff4(A)[1] > 1 or ff4(B)[1] > 1: continue
                s = A * x**4 + B * y**4; C, z = ff4(s)
                if C > 5000 or gcd(C, A * B) > 1: continue
                for q, num, den in (((A, B, C), x, y), ((C, -A, B), z, x), ((C, -B, A), z, y)):
                    a, b, _ = q
                    if all(num % p == 0 for p in primefactors(abs(a))) and all(den % p == 0 for p in primefactors(abs(b))) and (abs(a) > 1 or abs(b) > 1):
                        tests.append((q, (x, y, z)))
print('pool', len(tests), flush=True)
random.shuffle(tests); tests = tests[:int(sys.argv[2])]
bad = 0
for q, pt in tests:
    res = try_quotient(*q)
    print(q, pt, res[:70], flush=True)
    if res == 'EMPTY': bad += 1; print('UNSOUND', q, pt, flush=True)
print('tests', len(tests), 'unsound', bad)
