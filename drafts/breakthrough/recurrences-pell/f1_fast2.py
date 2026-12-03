"""Same enumeration as f1_search.py (family F1), vectorised in both regimes.  usage: f1_fast.py R [T]"""
import sys, numpy as np
from math import gcd, isqrt
from sympy import factorint
R = int(float(sys.argv[1])); N2 = 2*R*R
T = int(sys.argv[2]) if len(sys.argv) > 2 else 400   # threshold on N(A)
def quad(nmax):
    a = np.arange(1, isqrt(nmax)+1, dtype=np.int64); b = np.arange(0, isqrt(nmax)+1, dtype=np.int64)
    A, B = np.meshgrid(a, b, indexing='ij'); A = A.ravel(); B = B.ravel(); k = A*A+B*B <= nmax
    return A[k], B[k]
def gpow_np(r, i, k):
    zr = np.ones_like(r); zi = np.zeros_like(r)
    for _ in range(k): zr, zi = zr*r - zi*i, zr*i + zi*r
    return zr, zi
# W = F C^5 B^4 (python objects to be safe on overflow: components <= sqrt(N2) ~ 1.5e12*... fine in int64 since |W|<=sqrt(N2))
Wr, Wi = [], []
for F in [(1, 0), (3, 4), (3, -4)]:
    nF = F[0]**2+F[1]**2
    Cr, Ci = quad(int((N2/nF)**0.2)+1)
    for cr, ci in zip(Cr.tolist(), Ci.tolist()):
        nFC = nF*(cr*cr+ci*ci)**5
        if nFC > N2: continue
        c5 = (1, 0)
        for _ in range(5): c5 = (c5[0]*cr-c5[1]*ci, c5[0]*ci+c5[1]*cr)
        fc = (F[0]*c5[0]-F[1]*c5[1], F[0]*c5[1]+F[1]*c5[0])
        Br, Bi = quad(int((N2/nFC)**0.25)+1)
        nb = Br*Br+Bi*Bi; k = nb.astype(float)**4*nFC <= N2*1.0000001; Br = Br[k]; Bi = Bi[k]
        k = np.array([nFC*int(x)**4 <= N2 for x in (Br*Br+Bi*Bi).tolist()], dtype=bool); Br = Br[k]; Bi = Bi[k]
        b4r, b4i = gpow_np(Br, Bi, 4)   # |B^4| <= sqrt(N2)
        Wr.append(b4r*fc[0]-b4i*fc[1]); Wi.append(b4r*fc[1]+b4i*fc[0])
Wr = np.concatenate(Wr); Wi = np.concatenate(Wi)
WW = np.unique(np.stack([Wr, Wi], 1), axis=0); Wr, Wi = WW[:, 0], WW[:, 1]
nW = np.array([int(a)*int(a)+int(b)*int(b) for a, b in zip(Wr.tolist(), Wi.tolist())], dtype=object)
print('R', R, '#W', len(Wr), flush=True)
cand = set()
PR = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
def check(x, y):
    x = np.abs(x); y = np.abs(y)
    for XX, YY in ((x, y), (y, x)):
        m = (YY % 16 == 0) & (XX % 2 == 1) & (XX < YY) & (YY <= R)
        for p in PR:   # p | Y => p^5 | Y (p^4 for 5)
            q = p**4 if p == 5 else p**5
            m &= ~((YY % p == 0) & (YY % q != 0))
        for a, b in zip(XX[m].tolist(), YY[m].tolist()): cand.add((a, b))
def mul3(sr, si, wr, wi):
    a2r = sr*sr - si*si; a2i = 2*sr*si
    a3r = a2r*sr - a2i*si; a3i = a2r*si + a2i*sr
    return a3r*wr - a3i*wi, a3r*wi + a3i*wr
naW = np.array([int(round((N2//n) ** (1/3)))+1 for n in nW.tolist()], dtype=np.int64)
for j in range(len(naW)):
    while int(naW[j])**3 * int(nW[j]) > N2: naW[j] -= 1
# regime 1: W with naW >= T: loop over W, vectorise over A with N(A) <= naW
big = np.nonzero(naW >= T)[0]
print('regime1 W', len(big), flush=True)
for j in big.tolist():
    na = int(naW[j]); smax = isqrt(na); step = max(1, 3_000_000 // (smax + 1))
    tt = np.arange(0, smax + 1, dtype=np.int64)
    for s0 in range(1, smax + 1, step):   # chunk rows s to bound memory
        ss = np.arange(s0, min(s0 + step, smax + 1), dtype=np.int64)
        S, Tt = np.meshgrid(ss, tt, indexing='ij'); S = S.ravel(); Tt = Tt.ravel(); k = S*S + Tt*Tt <= na
        check(*mul3(S[k], Tt[k], Wr[j], Wi[j]))
# regime 2: A with N(A) < T: loop over A, vectorise over W with naW < T and N(A) <= naW
small = naW < T
Sa, Ta = quad(T-1)
print('regime2 A', len(Sa), 'W', int(small.sum()), flush=True)
for s, t in zip(Sa.tolist(), Ta.tolist()):
    k = small & (naW >= s*s+t*t)
    check(*mul3(np.int64(s), np.int64(t), Wr[k], Wi[k]))
print('candidates (Y%16==0, X odd, X<Y):', len(cand), flush=True)
def ok5(Y):
    f = factorint(Y)
    return all((e >= 4 if p in (2, 5) else e >= 5) for p, e in f.items())
def ok5quick(Y):   # strip primes < 2000 with exponent check; leftover must be 1 or a large 5th-power-ish (rare: fall back)
    y = Y
    for p in (2, 3, 5, 7, 11, 13):
        e = 0
        while y % p == 0: y //= p; e += 1
        if 0 < e < (4 if p in (2, 5) else 5): return False
    return True
hits = []; nyok = 0
for X, Y in sorted(cand, key=lambda p: p[1]):
    if gcd(X, Y) != 1 or not ok5quick(Y) or not ok5(Y): continue
    nyok += 1
    M = X*X + Y*Y; fm = factorint(M)
    good = all((e >= 2 if p == 5 else e >= 3) for p, e in fm.items())
    print('HIT' if good else 'Y-ok', X, Y, fm, factorint(Y), flush=True)
    if good: hits.append((X, Y))
print('Y-ok count', nyok, 'done hits', hits)
