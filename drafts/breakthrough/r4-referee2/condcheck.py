# Strict soundness test: for a genuine point P of a quotient (satisfying its congruence conditions), find its exact
# coordinates n (P = sum n_i G_i + t) and check EVERY individual condition test of mwsieve returns True at n mod e.
import sys, random, itertools; sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/r4-attack')
import mwsieve as M
from fermat4 import ff4
from math import gcd
from sympy import primefactors
from sage.all import QQ, ZZ, primes
random.seed(int(sys.argv[1]))
tests = []
for x in range(1, 31):
    for y in range(1, 31):
        if gcd(x, y) > 1: continue
        for A in range(1, 60):
            for B in range(1, 60):
                if gcd(A, B) > 1 or ff4(A)[1] > 1 or ff4(B)[1] > 1: continue
                s = A * x**4 + B * y**4; C, z = ff4(s)
                if C > 5000 or gcd(C, A * B) > 1: continue
                for q, num, den in (((A, B, C), x, y), ((C, -A, B), z, x), ((C, -B, A), z, y)):
                    a, b, _ = q
                    if all(num % p == 0 for p in primefactors(abs(a))) and all(den % p == 0 for p in primefactors(abs(b))) and (abs(a) > 1 or abs(b) > 1):
                        tests.append((q, num, den))
random.shuffle(tests); tests = tests[:int(sys.argv[2])]
fails = checked = 0
for (a, b, c), num, den in tests:
    m = M.model(a, b, c)
    if not m or not m['proved']: print('skip', (a, b, c)); continue
    E = m['E']; u = QQ(num) / den; al = m['alpha']; v2 = al * u**4 + m['beta']
    assert v2.is_square(); v = v2.sqrt()
    P = E([al * u**2, al * u * v]); r = len(m['gens'])
    found = None
    for t in m['tors']:
        for n in itertools.product(range(-12, 13), repeat=r):
            Q = t
            for ni, g in zip(n, m['gens']): Q += ni * g
            if Q == P: found = (t, n); break
        if found: break
    if not found: print('no coords', (a, b, c)); continue
    t, n = found
    conds = [M.delta_condition(m, t)]
    for p, _ in ZZ(abs(a)).factor():
        bc = M.bad_condition(m, int(p), True, t); bc and conds.append(bc)
    for p, _ in ZZ(abs(b)).factor():
        bc = M.bad_condition(m, int(p), False, t); bc and conds.append(bc)
    cnt = 0
    for l in primes(3, 20000):
        if (2 * a * b * c * m['k']) % l == 0: continue
        conds.append(M.good_condition(m, int(l), a, b, c, t)); cnt += 1
        if cnt >= 60: break
    bad = [i for i, (e, test) in enumerate(conds) if not test(tuple(x % e for x in n))]
    checked += 1
    print((a, b, c), (num, den), 'n=', n, 't=', t, 'nconds', len(conds), 'FAILED' if bad else 'ok', bad, flush=True)
    fails += bool(bad)
print('checked', checked, 'fails', fails)
