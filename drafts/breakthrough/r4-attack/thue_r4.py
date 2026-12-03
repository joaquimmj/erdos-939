"""r = 4, size-free: all coprime a + b = c (a, b, c 4-powerful) where two terms have 4-kernel <= KMAX and the third is <= AMAX.
4-kernel of a 4-powerful n: kappa(n) = prod_{p : 4 does not divide v_p(n)} p^(4 + v_p mod 4), so n = kappa(n) * y^4 and kappa in
K = {products over distinct primes of p^5, p^6, p^7} (1 included).  If b = B y^4, c = C x^4 (B, C in K) then C x^4 - B y^4 = a: one
Thue equation per (B, C, +-a), solved by PARI thue with thueinit(.,1) (unconditional).  Conversely each Thue solution with y != 0
and gcd(a, B y^4) = 1 IS an r = 4 solution (B y^4, C x^4 are 4-powerful for every x, y).
usage: python thue_r4.py KMAX AMAX"""
import sys, time, cypari2
from math import gcd
pari = cypari2.Pari(); pari.allocatemem(4 * 10**8)
from sympy import primerange

def kernels(M):
    out = [1]
    for p in primerange(2, int(M ** 0.2) + 2):
        out += [k * p**e for k in out for e in (5, 6, 7) if k * p**e <= M and k % p]
    return sorted(set(out))

def four_powerful(M):
    out = [1]
    for p in primerange(2, int(M ** 0.25) + 2):
        new = []
        for k in out:
            q = p**4
            while k * q <= M: new.append(k * q); q *= p
        out += new
    return sorted(out)

def is4pow(n):
    return all(e >= 4 for e in pari.factor(n)[1])

if __name__ == '__main__':
    KMAX, AMAX = int(float(sys.argv[1])), int(float(sys.argv[2]))
    K, A = kernels(KMAX), four_powerful(AMAX)
    assert all(is4pow(k) for k in K[1:]) and all(is4pow(a) for a in A[1:])
    pairs = [(B, C) for i, B in enumerate(K) for C in K[i:] if gcd(B, C) == 1]   # (1,1) included, B = C > 1 excluded
    print(f'KMAX={KMAX} AMAX={AMAX} |K|={len(K)} |A|={len(A)} pairs={len(pairs)}', flush=True)
    t0, sols, nthue = time.time(), [], 0
    for B, C in pairs:
        T = pari.thueinit(pari(f'{C}*x^4-{B}'), 1)
        if len(sols) == 0 and pairs.index((B, C)) % 50 == 0: print(f"pair {pairs.index((B, C))} B={B} C={C} t={time.time()-t0:.0f}s", flush=True)
        for a in A:
            for s in (1, -1):
                nthue += 1
                for x, y in pari.thue(T, s * a):
                    x, y = abs(int(x)), abs(int(y))
                    if x == 0 or y == 0: continue
                    b, c = (B * y**4, C * x**4) if s == 1 else (C * x**4, B * y**4)   # s=-1: B y^4 - C x^4 = a
                    assert a + b == c
                    if gcd(a, b) == 1 and len({a, b}) == 2:
                        assert is4pow(b) and is4pow(c) and (a == 1 or is4pow(a))
                        sols.append((a, b, c)); print('SOLUTION', a, b, c, flush=True)
    print(f'done: {nthue} Thue equations, {time.time()-t0:.0f}s, solutions (a=1 allowed): {sorted(set(sols))}')
