"""Filter a list of abc triples (lines 'c a', b = c - a) for triples whose three terms are all r-powerful, r = 3, 4, 5.
Usage: zcat big_triples.gz | python3 -I filter_triples.py > out.txt
Exact for every n < 1000**6 = 1e18 * 1e0 ... precisely: after removing primes < 1000 the cofactor m has all primes > 1000;
for r >= 3 and m < 1e18 (so m < 1000^6) m is r-powerful iff m == 1 or m is a perfect k-th power with every prime exponent >= r,
which for m < 1000^(2r) means m = p^e (e >= r) or (pq)^3-type (r = 3 only, needs m >= 1e18). We test: m == 1, or m = t^k for some
k >= r (then every exponent is a multiple of k >= r, hence r-powerful), or k = 3 when r = 3. Any r-powerful m with primes > 1000 and
m < 1000^(2r) has a single prime (=> perfect e-th power, e >= r) or r = 3 and m = p^3 q^3 = (pq)^3 (< 1000^9 always as m < 2^63 <1e19
< 1000^7 excludes p^3 q^4 and three primes). So the test is exact for n < 2^63. Asserted below."""
import sys, gmpy2
from math import gcd
SMALL = [p for p in range(2, 1000) if all(p % q for q in range(2, int(p**.5) + 1))]
P = 1
for p in SMALL: P *= p

def rpow(n, r):
    """True iff n is r-powerful (r >= 3), exact for 1 <= n < 2**63."""
    assert 0 < n < 2**63 and r >= 3
    g = gcd(n, P)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0: n //= p; e += 1
                if e < r: return False
    if n == 1: return True
    if n < 1000**r: return False  # a prime > 1000 to a power >= r exceeds this
    for k in range(r, 64):
        root, exact = gmpy2.iroot(n, k)
        if exact: return True
        if root < 1000: break
    return False

def selftest():
    import random
    from sympy import factorint
    random.seed(1)
    for _ in range(3000):
        n = random.choice([random.randrange(2, 2**63), 1009**random.randint(3, 6) * random.choice([1, 8, 81, 2**5 * 3**4]),
                           (1009 * 1013)**3, 7**3 * 1009**4, 2**4 * 3**5 * 1019**4, random.randrange(2, 10**6)**3])
        if n >= 2**63: continue
        f = factorint(n)
        for r in (3, 4, 5):
            assert rpow(n, r) == (min(f.values()) >= r), (n, r)

if __name__ == '__main__':
    selftest()
    cnt = {3: 0, 4: 0, 5: 0}; N = 0; bad = 0
    for line in sys.stdin:
        c, a = map(int, line.split()); b = c - a; N += 1
        if gcd(a, b) != 1 or not 0 < a <= b: bad += 1
        for r in (3, 4, 5):
            if rpow(c, r) and rpow(a, r) and rpow(b, r):
                cnt[r] += 1; print(f'r>={r}: {a} + {b} = {c}', flush=True)
            else:
                break
    print(f'# read {N} triples, {bad} not (coprime, 0<a<=b); counts all-r-powerful: {cnt}')
