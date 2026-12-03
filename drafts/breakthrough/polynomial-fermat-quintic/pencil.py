#!/home/user/sage-venv/bin/python
# For the FAMILY dim 2 hits of grid.py (pencils of (n,n) curves through the prescribed grid points),
# find all members with a singular point (in all 4 affine charts of P1xP1) and compute their genus.
# Usage: pencil.py n p gridoutput
import sys, re, ast
from sage.all import GF, matrix, PolynomialRing, Curve, QQ
n, p = int(sys.argv[1]), int(sys.argv[2])
F = GF(p); B = sorted([b for b in F if b**5 == -1])
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
def rowcond(x, y): return [x**a * y**c for a, c in mons]
def dx(x, y): return [a * x**(a-1) * y**c if a else 0 for a, c in mons]
def dy(x, y): return [c * x**a * y**(c-1) if c else 0 for a, c in mons]
R3 = PolynomialRing(F, 'x,y,l'); x, y, l = R3.gens()
for line in open(sys.argv[3]):
    if 'FAMILY' not in line: continue
    A = ast.literal_eval(line.split('HIT ')[1].split(' FAMILY')[0])
    C = []
    for i in range(5):
        for j in range(5):
            if A[i][j] >= 1: C.append(rowcond(B[i], B[j]))
            if A[i][j] >= 2: C += [dx(B[i], B[j]), dy(B[i], B[j])]
    K = matrix(F, C).right_kernel().basis()
    if len(K) != 2: print('skip dim', len(K)); continue
    G1, G2 = [sum(v[m] * x**a * y**c for m, (a, c) in enumerate(mons)) for v in K]
    G = G1 + l*G2
    lam = 1
    charts = [G, G.subs(x=1/x)*x**n, G.subs(y=1/y)*y**n, G.subs(x=1/x, y=1/y)*x**n*y**n]
    charts = [R3(c.numerator()) if hasattr(c, 'numerator') else R3(c) for c in charts]
    for c in charts:
        J = R3.ideal([c, c.derivative(x), c.derivative(y)]).elimination_ideal([x, y])
        lam *= J.gens()[0] if J.gens()[0] != 0 else 1
    # members l = oo (G2) too
    Rl = PolynomialRing(F, 'L'); L = Rl.gen()
    poly = Rl(lam.subs(x=0, y=0).univariate_polynomial()) if lam != 1 else Rl(1)
    out = []
    for fac, e in poly.factor():
        k = fac.degree(); Fk = GF(p**k, 'w'); r = fac.change_ring(Fk).roots()[0][0]
        S2 = PolynomialRing(Fk, 'x,y'); X, Y = S2.gens()
        H = S2(G1) + r*S2(G2)
        hf = H.factor()
        gg = Curve(H).genus() if len(hf) == 1 and hf[0][1] == 1 else 'reducible %s' % [(f.degree(), e) for f, e in hf]
        out.append((k, gg))
    H = G2; hf = H.factor()
    out.append(('inf', Curve(PolynomialRing(F,'x,y')(H)).genus() if len(hf) == 1 and hf[0][1] == 1 else 'reducible'))
    print('PENCIL', A, 'singular members (field degree, genus):', out, flush=True)
