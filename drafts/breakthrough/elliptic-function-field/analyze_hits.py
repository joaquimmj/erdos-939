"""For each HIT line of scan_h.py (h = 2), recover the divisors A_i over F_{p^2} and classify the hit.
A = div(sigma) + O + P_k, sigma = c0 + c1 (y + y_k)/(x - x_k): A = the residual pair of the line through -P_k with slope
-c0/c1 (c1 = 0: A = O + P_k).  P_k = O: sigma = c0 + c1 x, A = {Q, -Q} with x(Q) = -c0/c1 (c1 = 0: A = 2O).
usage: analyze_hits.py p file"""
import sys, re, ast
from collections import Counter
from sage.all import GF, EllipticCurve, PolynomialRing

p = int(sys.argv[1]); F2 = GF(p**2, 'w'); R = PolynomialRing(F2, 'X'); X = R.gen()

def roots2(f):
    rs = []
    for r, m in f.roots(): rs += [r]*m
    return rs

def divisor(E, A, Pk, c):
    c0, c1 = F2(c[0]), F2(c[1])
    if c1 == 0: return [E(0), Pk] if not Pk.is_zero() else [E(0), E(0)]
    if Pk.is_zero():
        x0 = -c0/c1
        Q = E.lift_x(x0); return [Q, -Q]
    xk, yk = Pk.xy(); lam = -c0/c1
    # line y = -yk + lam (x - xk) through -P_k ; x-roots of cubic minus x_k
    line = -yk + lam*(X - xk)
    cub = X**3 + A[0]*X + A[1] - line**2
    q = cub // (X - xk)
    out = []
    for xr in roots2(q):
        out.append(E(xr, line(xr)))
    return out

for ln in open(sys.argv[2]):
    if not ln.startswith('HIT'): continue
    m = re.search(r"E= \((\d+), (\d+)\) j= (\d+) T= \((\d+), (\d+)\) P0= (O|\(\d+, \d+\)) classes= (\[.*?\]) sigmas= (\[.*\])", ln)
    A0, B0, j, tx, ty = (int(m.group(i)) for i in range(1, 6))
    ks = ast.literal_eval(m.group(7)); sig = ast.literal_eval(m.group(8))
    E = EllipticCurve(F2, [A0, B0]); T = E(tx, ty)
    P0 = E(0) if m.group(6) == 'O' else E(*ast.literal_eval(m.group(6)))
    divs = [divisor(E, (A0, B0), P0 + k*T, c) for k, c in zip(ks, sig)]
    assert all(len(d) == 2 for d in divs), divs
    for d, k in zip(divs, ks): assert d[0] + d[1] == P0 + k*T, 'class'
    cnt = Counter(tuple(Q) for d in divs for Q in set(tuple(Q) for Q in d))
    common = sum(1 for n in cnt.values() if n == 4)
    shared = sum(1 for n in cnt.values() if n >= 2)
    fp = all(all(c in GF(p) for c in Q) for d in divs for Q in d)
    key = lambda d: tuple(sorted(tuple(Q) for Q in d))
    S = sorted(key(d) for d in divs)
    neg = sorted(key([-Q for Q in d]) for d in divs) == S
    has_O = any(Q.is_zero() for d in divs for Q in d)
    sym = 'neg-sym' if neg else ''
    print(f"j={j} P0={m.group(6)} k={ks} common={common} shared={shared} Fp={fp} O_in={has_O} {sym}",
          "A=", [['O' if Q.is_zero() else tuple(Q.xy()) for Q in d] for d in divs])
