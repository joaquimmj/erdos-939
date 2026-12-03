#!/home/user/sage-venv/bin/python
# Second half of pencil2.py, mod p only.  For a pencil (dim-2 kernel) with cached singular-member eliminants:
# every singular member with l of degree > 1 over K = Q(zeta10), and the member l = oo, is reduced at a prime above
# p (zeta10 -> zp, p = 1 mod 10 chosen so that the eliminants split into distinct linear factors and denominators are
# units).  If the reduction has bidegree (n,n), is absolutely irreducible (no factor over GF(p^3); conjugate components
# would have bidegree (n/k,n/k), k | n = 3) and has geometric genus >= 1, the member over Qbar is not rational.
# Also: geometric genus of a generic member, mod p.  Usage: pencil_modp.py n famfile p
import sys, ast, os
from sage.all import CyclotomicField, matrix, PolynomialRing, Curve, GF, load
n, p = int(sys.argv[1]), int(sys.argv[3])
K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
def falling(a, k):
    r = 1
    for i in range(k): r *= a - i
    return r
def conds(A):
    C = []
    for i in range(5):
        for j in range(5):
            x, y = B[i], B[j]
            if A[i][j] >= 1: C.append([x**a * y**c for a, c in mons])
            for k in range(1, A[i][j]):
                C.append([falling(a, k) * x**(a-k) * y**c if a >= k else 0 for a, c in mons])
                C.append([falling(c, k) * x**a * y**(c-k) if c >= k else 0 for a, c in mons])
    return C
Fp = GF(p); zp = [a for a in Fp if a != 0 and a.multiplicative_order() == 10][0]
def red(c): return Fp(c.polynomial().change_ring(Fp)(zp))
F3 = GF(p**3, 'v'); Rp = PolynomialRing(Fp, 'x,y'); R3 = PolynomialRing(F3, 'x,y')
def check(H):   # H over Fp
    fac = R3(H).factor()
    ai = H.degrees() == (n, n) and len(fac) == 1 and fac[0][1] == 1
    return 'absirr %s genus %s' % (ai, Curve(H).genus() if ai else '-')
for line in open(sys.argv[2]):
    A = ast.literal_eval(line.split('FAMILY 2 ')[1])
    Ker = matrix(K, conds(A)).right_kernel().basis()
    G1, G2 = [Rp({(a, c): red(v[m]) for m, (a, c) in enumerate(mons)}) for v in Ker]
    print('PENCIL', A, 'generic (l=7) mod p:', check(G1 + 7*G2), ' l=oo:', check(G2), flush=True)
    cache = 'pencil_cache_%d.sobj' % abs(hash(A))
    if not os.path.exists(cache): print('   no cache'); continue
    fs = set(f.univariate_polynomial() for s in load(cache) if s[0] == 'chart' for e in s[3] for f, m in e if f.degree() > 1)
    # members singular at a tangential base point (missed by the saturated eliminant): exact over K, chart (0,0) and
    # the other charts, l = -dG1/dG2 at the point
    S = PolynomialRing(K, 'x,y,l'); x, y, l = S.gens()
    for sx in (0, 1):
        for sy in (0, 1):
            H1, H2 = [S(sum(v[m] * x**a * y**c for m, (a, c) in enumerate(mons))) for v in Ker]
            if sx: H1, H2 = [S((h.subs(x=1/x) * x**n).numerator()) for h in (H1, H2)]
            if sy: H1, H2 = [S((h.subs(y=1/y) * y**n).numerator()) for h in (H1, H2)]
            I = S.ideal([H1, H2, H1.derivative(x) + l*H2.derivative(x), H1.derivative(y) + l*H2.derivative(y)])
            for e in I.elimination_ideal([x, y]).gens():
                for f, m in e.factor():
                    print('   tangential-base member eliminant factor degree', f.degree(), 'chart', sx, sy, flush=True)
                    f = f.univariate_polynomial()
                    if f.degree() == 1: print('     l =', f.roots()[0][0], ' (K-rational: see pencil2 output if equal to a listed one)')
                    fs.add(f)
    for f in fs:
        fp = PolynomialRing(Fp, 'L')([red(c) for c in f.list()])
        assert fp.degree() == f.degree() and fp.is_squarefree()
        for g, m in fp.factor():
            if g.degree() > 1: print('   (factor of degree', g.degree(), 'mod p: choose another p)'); continue
            print('   member of degree', f.degree(), ':', check(G1 + g.roots()[0][0]*G2), flush=True)
