"""Count 4-full n <= X without enumerating them: every 4-full n is uniquely x^4 * b^5 * c^6 * d^7 with b, c, d
squarefree and pairwise coprime (x arbitrary), so #{n <= X} = sum over such D = b^5 c^6 d^7 <= X of floor((X/D)^(1/4)).
Independent of r4check.c's prime recursion. Self-check against the definition for X <= 10^7."""
import sys
from math import gcd, isqrt

def iroot(n, k):
    x = int(round(n ** (1.0 / k))) if n < 1 << 1000 else 1 << (n.bit_length() // k + 1)
    while x ** k > n: x -= 1
    while (x + 1) ** k <= n: x += 1
    return x

def sqfree_upto(m):
    s = bytearray([1]) * (m + 1)
    for p in range(2, isqrt(m) + 1):
        for j in range(p * p, m + 1, p * p): s[j] = 0
    return [i for i in range(1, m + 1) if s[i]]

def count(X):
    sf = sqfree_upto(iroot(X, 5))
    tot = 0
    for d in sf:
        D7 = d ** 7
        if D7 > X: break
        for c in sf:
            D6 = D7 * c ** 6
            if D6 > X: break
            if gcd(c, d) != 1: continue
            for b in sf:
                D = D6 * b ** 5
                if D > X: break
                if gcd(b, c * d) != 1: continue
                tot += iroot(X // D, 4)   # floor((X/D)^(1/4)) = iroot(floor(X/D), 4)
    return tot

def brute(X):
    def full4(n):
        p = 2
        while p * p <= n:
            if n % p == 0:
                e = 0
                while n % p == 0: n //= p; e += 1
                if e < 4: return False
            p += 1
        return n == 1
    return sum(1 for n in range(1, X + 1) if full4(n))

if __name__ == '__main__':
    for X in (10**4, 10**5, 10**6):
        assert count(X) == brute(X), X
    print('self-check vs definition ok (X <= 1e6)')
    for X in (10**22, 2 * 10**22):
        print(X, count(X))
