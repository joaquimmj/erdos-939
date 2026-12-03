"""Family F1 (r=5):  (X+Y)^5 + (Y-X)^5 + 8 Y^5 = 10 Y (X^2+Y^2)^2,   0 < X < Y, gcd(X,Y)=1, X odd, Y even.
Equivalently 4u^5 + 4v^5 + (u+v)^5 = 5(u+v)(u^2+v^2)^2.  The three left terms are 5-powerful iff 2|Y.
Right term 5-powerful iff  v2(Y)>=4, v5(Y)>=4 (if 5|Y), other primes of Y exponent >=5,
and M = X^2+Y^2 has every prime p!=5 with v_p>=3 and v_5(M) != 1.
M odd, primitive => X+iY = unit * A^3 B^4 C^5 F with F in {1,(2+i)^2,(2-i)^2}: enumerate all such Z with |Y| <= R.
Exhaustive for Y <= R (every valid pair is produced: each exponent e>=3 is 3a + 4b + 5c with b,c in {0,1}).
usage: f1_search.py R"""
import sys, numpy as np
from math import gcd, isqrt
from sympy import factorint
R = int(float(sys.argv[1])); N2 = 2*R*R          # bound on N(Z) = X^2+Y^2 < 2Y^2
def gmul(a, b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def gpow(a, k):
    r = (1, 0)
    for _ in range(k): r = gmul(r, a)
    return r
def firstquad(nmax):  # Gaussian ints a+bi, a>0, b>=0, a^2+b^2 <= nmax (one per associate class), as python list
    out = []
    for a in range(1, isqrt(nmax)+1):
        for b in range(0, isqrt(nmax - a*a)+1): out.append((a, b))
    return out
# W = B^4 C^5 F, N(W) <= N2
Ws = set()
Fs = [(1, 0), (3, 4), (3, -4)]
Bl = firstquad(int(N2**0.25)+1)
Cl = firstquad(int(N2**0.2)+1)
for F in Fs:
    nF = F[0]**2+F[1]**2
    for C in Cl:
        nC = (C[0]**2+C[1]**2)**5
        if nF*nC > N2: continue
        FC = gmul(F, gpow(C, 5))
        for B in Bl:
            nB = (B[0]**2+B[1]**2)**4
            if nF*nC*nB > N2: continue
            Ws.add(gmul(FC, gpow(B, 4)))
Ws = sorted(Ws, key=lambda w: w[0]**2+w[1]**2)
print('R', R, '#W', len(Ws), flush=True)
cand = set()
def check(x, y):   # x, y int64 arrays (components of Z); test both orientations
    x = np.abs(x); y = np.abs(y)
    for XX, YY in ((x, y), (y, x)):
        m = (YY % 16 == 0) & (XX % 2 == 1) & (XX < YY) & (YY <= R)
        for a, b in zip(XX[m].tolist(), YY[m].tolist()): cand.add((a, b))
# A enumeration, vectorised: for each W, all A with N(A)^3 * N(W) <= N2
amax = int(round(N2 ** (1/6))) + 2
for W in Ws:
    nW = W[0]**2 + W[1]**2
    lim = (N2 // nW)
    na = int(round(lim ** (1/3))) + 1
    while na**3 > lim: na -= 1
    if na < 1: continue
    s = np.arange(1, isqrt(na)+1, dtype=np.int64)
    # build first-quadrant A grid with s^2+t^2 <= na, chunked by s
    for s0 in range(0, len(s), 2000):
        ss = s[s0:s0+2000]
        tmax = isqrt(na)
        t = np.arange(0, tmax+1, dtype=np.int64)
        S, T = np.meshgrid(ss, t, indexing='ij'); S = S.ravel(); T = T.ravel()
        k = S*S + T*T <= na; S = S[k]; T = T[k]
        # A^3
        a2r = S*S - T*T; a2i = 2*S*T
        a3r = a2r*S - a2i*T; a3i = a2r*T + a2i*S
        zr = a3r*W[0] - a3i*W[1]; zi = a3r*W[1] + a3i*W[0]
        check(zr, zi)
print('candidates (Y%16==0, X odd, X<Y):', len(cand), flush=True)
def ok5(Y):
    f = factorint(Y)
    return all((e >= 4 if p in (2, 5) else e >= 5) for p, e in f.items())
hits = []
for X, Y in sorted(cand, key=lambda p: p[1]):
    if gcd(X, Y) != 1: continue
    # quick: odd part of Y without 5 must be 5-powerful
    if not ok5(Y): continue
    M = X*X + Y*Y
    fm = factorint(M)
    if all((e >= 2 if p == 5 else e >= 3) for p, e in fm.items()) and (5 not in fm or Y % 5):
        hits.append((X, Y)); print('HIT', X, Y, fm, factorint(Y), flush=True)
    else:
        print('Y-ok', X, Y, fm, factorint(Y), flush=True)
print('done hits', hits)
