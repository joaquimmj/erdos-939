"""Near misses for r = 4 (and r = 5) in abc-triple lists ('c a' per line, b = c - a, c < 2^63).
defect_r(n) = product of p^e over primes with 0 < e < r, computed exactly when it is < 1000 (primes >= 1000 with exponent < r
make the defect >= 1000, reported as None). Exactness: after removing primes < 1000 the cofactor m (all primes > 1000) has
defect 1 iff it is r-powerful iff (m < 2^63) m == 1 or m is a perfect k-th power for some k >= r (see filter_triples.py).
Output: triples with defect(a)*defect(b)*defect(c) <= DMAX, plus counts of triples with exactly 2 terms r-powerful.
Usage: zcat f1.gz f2.gz | python3 -I near_miss.py r DMAX"""
import sys, gmpy2
from math import gcd
SMALL = [p for p in range(2, 1000) if all(p % q for q in range(2, int(p**.5) + 1))]
P = 1
for p in SMALL: P *= p

def defect(n, r):
    d = 1
    g = gcd(n, P)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while n % p == 0: n //= p; e += 1
                if e < r: d *= p**e
    if n == 1: return d
    if n < 1000**r: return None
    for k in range(r, 64):
        root, exact = gmpy2.iroot(n, k)
        if exact: return d
        if root < 1000: break
    return None

if __name__ == '__main__':
    r, DMAX = int(sys.argv[1]), int(sys.argv[2])
    assert defect(2**4 * 3 * 1009**4, 4) == 3 and defect(5**3 * 7**4, 4) == 125 and defect(1013**3, 4) is None and defect(1, 4) == 1
    two = 0; N = 0; hits = []
    for line in sys.stdin:
        c, a = map(int, line.split()); b = c - a; N += 1
        dc, da = defect(c, r), defect(a, r)
        ones = (dc == 1) + (da == 1)
        if ones == 0 and (dc is None or da is None or da * dc > DMAX): continue  # neither a near miss nor two-of-three
        db = defect(b, r)
        if ones + (db == 1) >= 2: two += 1
        if None not in (da, db, dc) and da * db * dc <= DMAX: hits.append((da * db * dc, a, b, c, da, db, dc))
    hits.sort()
    for h in hits: print(f'defect {h[0]}: {h[1]} + {h[2]} = {h[3]}   (defects {h[4]}, {h[5]}, {h[6]})')
    print(f'# r={r} DMAX={DMAX}: read {N} triples; {len(hits)} with total defect <= DMAX; '
          f'{two} triples have at least two exactly {r}-powerful terms (third arbitrary)')
