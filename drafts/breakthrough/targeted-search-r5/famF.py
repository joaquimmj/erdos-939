"""Fast exhaustive search in family F (r=5):
    (Y-X)^5 + (X+Y)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2,   0 < X < Y, gcd(X,Y) = 1.
a, b are fifth powers, c = 8Y^5 is 5-powerful iff Y even; e = 10 Y n^2 with n = X^2+Y^2 coprime to Y.
e is 5-powerful  <=>  v2(Y) >= 4, every prime q | n has v_q(n) >= 3 (v_5(n) >= 2 suffices),
                      [5^4 | Y or 25 | n], and Y / (2^v2 5^v5) is 5-powerful (with v5(Y) in {0} or >= 4).
n is odd and primitive, so every prime of n is 1 mod 4.  We enumerate all such "cube-full" n <= 2 T^2 with their
factorisation, list every primitive representation n = x^2 + y^2 through Gaussian primes, and test Y = max(x,y).
usage: python3 famF.py T     (all solutions with Y <= T)"""
import sys, time
from math import isqrt, gcd
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import primes_upto, iroot

def gauss_prime(p):   # p = a^2 + b^2 for p = 1 mod 4 (Hermite-Serret / Cornacchia)
    c = 2
    while pow(c, (p - 1) // 2, p) != p - 1: c += 1
    x = pow(c, (p - 1) // 4, p); a, b = p, x
    while b * b > p: a, b = b, a % b
    r = isqrt(p - b * b); assert b * b + r * r == p
    return (b, r)

def gmul(z, w): return (z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0])
def gpow(z, e):
    r = (1, 0)
    for _ in range(e): r = gmul(r, z)
    return r

def five_powerful_cofactor(m, SP):
    """True iff m (coprime to 10) is 5-powerful. SP: primes list; any prime factor is <= m^(1/5)."""
    for p in SP:
        if p ** 5 > m: break
        if m % p == 0:
            e = 0
            while m % p == 0: m //= p; e += 1
            if e < 5: return False
    return m == 1

def search(T, log=None, allreps=None, wfun=None):
    N = 2 * T * T
    PS = [p for p in primes_upto(iroot(N, 3) + 1) if p % 4 == 1]
    G = {p: gauss_prime(p) for p in PS}
    SP = [p for p in primes_upto(iroot(T, 5) + 2) if p > 5]
    sols = []; cnt = [0, 0]
    def check(n, zs, has25):
        cnt[0] += 1
        for z in zs:
            x, y = abs(z[0]), abs(z[1])
            X, Y = min(x, y), max(x, y)
            if Y > T or X == 0: continue
            cnt[1] += 1
            if allreps is not None: allreps.append((X, Y))
            if wfun is not None: cnt.append(wfun(X, Y))
            v2 = (Y & -Y).bit_length() - 1
            if v2 < 4: continue
            m = Y >> v2; v5 = 0
            while m % 5 == 0: m //= 5; v5 += 1
            if v5 not in (0,) and v5 < 4: continue
            if not has25 and v5 < 4: continue
            if five_powerful_cofactor(m, SP):
                assert X * X + Y * Y == n and gcd(X, Y) == 1
                sols.append((X, Y))
    def rec(i, n, zs, has25):
        if n > 1: check(n, zs, has25)
        for j in range(i, len(PS)):
            p = PS[j]; emin = 2 if p == 5 else 3
            if n * p ** emin > N: break
            e = emin; pe = p ** e
            while n * pe <= N:
                pi = gpow(G[p], e)
                if n == 1: nz = [pi]                      # conjugation symmetry: fix the first choice
                else:
                    pc = (pi[0], -pi[1]); nz = [gmul(z, pi) for z in zs] + [gmul(z, pc) for z in zs]
                rec(j + 1, n * pe, nz, has25 or p == 5)
                e += 1; pe *= p
    rec(0, 1, [(1, 0)], False)
    return sols, cnt

def test(T=3000):
    from math import gcd
    def cubefull(n):
        from sympy import factorint
        return all(e >= 3 or (p == 5 and e >= 2) for p, e in factorint(n).items())
    bf = sorted((X, Y) for Y in range(2, T+1) for X in range(1, Y) if gcd(X, Y) == 1 and (X + Y) % 2 and cubefull(X*X + Y*Y))
    reps = []; search(T, allreps=reps)
    assert sorted(reps) == bf, (len(reps), len(bf)); print('test ok', len(bf))

if __name__ == '__main__' and sys.argv[1] == 'test': test(int(sys.argv[2])); sys.exit()
if __name__ == '__main__':
    T = int(float(sys.argv[1])); t = time.time()
    sols, cnt = search(T)
    print(f'family F, Y <= {T}: n enumerated={cnt[0]}, representations with Y<=T={cnt[1]}, solutions={len(sols)}, time={time.time()-t:.1f}s')
    for X, Y in sorted(sols, key=lambda s: s[1]):
        n = X*X + Y*Y
        print(f'X={X} Y={Y}  a=(Y-X)^5 b=(X+Y)^5 c=8Y^5 e=10Y(X^2+Y^2)^2  e~{float(10*Y*n*n):.4g}')
