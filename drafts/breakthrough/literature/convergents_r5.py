"""r = 5, lopsided slice, via continued fractions (Thue/Legendre mechanism).
Look for a + b + c = e (5-powerful, gcd(a,b,c) = 1) with c = C z^5, e = D w^5, C, D fifth-power-free <= K, rad(C) | z,
rad(D) | w, and m := a + b = D w^5 - C z^5 in (0, M].
Lemma (proved in NOTES.md): if 0 < D w^5 - C z^5 = m < 2.5 C^(4/5) D^(1/5) z^3 then w/z (reduced) is a convergent of
theta = (C/D)^(1/5) (Legendre). If e > E0 then z^5 > (E0 - M)/C, so for M below the per-pair bound checked here, EVERY such
solution with e > E0 and z <= QMAX is found. (e <= E0 = 1e22 is the repo's exhaustive range.)
usage: /home/user/sage-venv/bin/python convergents_r5.py K M QMAX     (controls: ... control)"""
import sys, time, cypari2
from math import gcd, isqrt
pari = cypari2.Pari(); pari.allocatemem(2 * 10**8); pari.set_real_precision(700)

def five_powerful(M):
    out, p = [1], 2
    while p**5 <= M:
        new = []
        for k in out:
            q = p**5
            while k * q <= M:
                new.append(k * q); q *= p
        out += new
        p = int(pari.nextprime(p + 1))
    return sorted(out)

def rad(n): return int(pari('factorback(factor(%d)[,1])' % n)) if n > 1 else 1
def fpf(n): return all(e < 5 for e in pari.factor(n)[1])

def reps(m, P5, S5):
    """all (a, b), 1 < a < b, a + b = m, both 5-powerful"""
    return [(a, m - a) for a in P5 if 1 < a < m - a and (m - a) in S5]

def scan_pair(C, D, M, QMAX, P5, S5):
    theta = pari('(%d/%d)^(1/5)' % (C, D))
    cf = pari.contfrac(theta)
    h0, h1, k0, k1, hits = 0, 1, 1, 0, []
    for ai in list(cf)[:-5]:                       # drop tail terms (precision)
        ai = int(ai); h0, h1 = h1, ai * h1 + h0; k0, k1 = k1, ai * k1 + k0
        w, z = h1, k1
        if z > QMAX: break
        m0 = D * w**5 - C * z**5
        if m0 <= 0: continue
        g = 1
        while g**5 * m0 <= M:
            W, Z, m = g * w, g * z, g**5 * m0
            if W % rad(D) == 0 and Z % rad(C) == 0:
                c = C * Z**5
                for a, b in reps(m, P5, S5):
                    if gcd(gcd(a, b), c) == 1 and c not in (a, b):
                        hits.append((a, b, c, D * W**5))
            g += 1
    return hits

def main():
    K, M, QMAX = int(float(sys.argv[1])), int(float(sys.argv[2])), int(float(sys.argv[3]))
    E0 = 10**22
    P5 = five_powerful(M); S5 = set(P5)
    F = [n for n in range(1, K + 1) if fpf(n)]
    print(f'K={K} M={M:.3g} QMAX={QMAX:.3g} |5-powerful<=M|={len(P5)} |fifth-power-free<=K|={len(F)}', flush=True)
    t0, npairs, sols = time.time(), 0, []
    for C in F:
        for D in F:
            if C == D: continue
            zmin3 = ((E0 - M) / C) ** 0.6                       # z^3 lower bound when e > E0
            assert M < 2.5 * C**0.8 * D**0.2 * zmin3, (C, D)   # completeness condition of the lemma
            h = scan_pair(C, D, M, QMAX, P5, S5); npairs += 1
            for s in h: print('HIT', C, D, s, flush=True); sols.append(s)
        if C % 50 == 0: print(f'C={C} pairs={npairs} t={time.time()-t0:.0f}s hits={len(sols)}', flush=True)
    print(f'DONE pairs={npairs} hits={len(sols)} t={time.time()-t0:.0f}s')

def control():
    """positive controls: the two known solutions written as c = C z^5, e = D w^5, found by direct small-z scan"""
    P5 = five_powerful(10**13); S5 = set(P5)
    for C, D, z, w in [(1029, 1521, 42, 39), (200, 9, 90, 183)]:
        m = D * w**5 - C * z**5
        print('control', C, D, z, w, 'm =', m, 'reps', reps(m, P5, S5),
              'convergent?', any((h, k) == (w // gcd(w, z), z // gcd(w, z)) for h, k in convs(C, D)))

def convs(C, D):
    cf = pari.contfrac(pari('(%d/%d)^(1/5)' % (C, D))); h0, h1, k0, k1 = 0, 1, 1, 0
    for ai in list(cf)[:40]:
        ai = int(ai); h0, h1 = h1, ai * h1 + h0; k0, k1 = k1, ai * k1 + k0; yield h1, k1

if __name__ == '__main__':
    control() if sys.argv[-1] == 'control' else main()
