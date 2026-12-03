#!/home/user/sage-venv/bin/python
# Exact treatment of the dim-2 kernels (pencils) of grid_exact.py, n = 3, over K = Q(zeta10).
# A member G1 + l G2 is singular at P iff rank [[G1,G1x,G1y],[G2,G2x,G2y]](P) <= 1.  We compute the 0-dim locus
# of the 2x2 minors in each of the 4 affine charts of P1xP1 (2-variable Groebner over K), read off l at each point,
# and compute the geometric genus of every singular member (and of the generic member).
# Usage: pencil2.py n   (recomputes the FAMILY matrices from grid_exact's conditions)
import sys, ast
from sage.all import CyclotomicField, matrix, PolynomialRing, Curve, QQ
n = int(sys.argv[1])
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
fams = [ast.literal_eval(l.split('FAMILY 2 ')[1]) for l in open(sys.argv[2]) if l.startswith('FAMILY 2')]
R = PolynomialRing(K, 'x,y'); X, Y = R.gens()
S = PolynomialRing(K, 'x,y,l'); x, y, l = S.gens()
for A in fams:
    Ker = matrix(K, conds(A)).right_kernel().basis()
    assert len(Ker) == 2
    G1, G2 = [sum(v[m] * X**a * Y**c for m, (a, c) in enumerate(mons)) for v in Ker]
    gen = G1 + 7*G2   # a 'generic' member (l = 7); genus of generic member
    out = {}  # generic genus: see pencil_modp.py
    import os
    from sage.all import save, load
    cache = 'pencil_cache_%d.sobj' % abs(hash(A))
    sing = load(cache) if os.path.exists(cache) else []
    for sx in ((0, 1) if not sing else ()):
        for sy in (0, 1):
            H1, H2 = G1, G2
            if sx: H1, H2 = [R(h.subs(x=1/X) * X**n) for h in (H1, H2)]
            if sy: H1, H2 = [R(h.subs(y=1/Y) * Y**n) for h in (H1, H2)]
            M = matrix(R, [[H1, H1.derivative(X), H1.derivative(Y)], [H2, H2.derivative(X), H2.derivative(Y)]])
            I = R.ideal(M.minors(2))
            if I.dimension() > 0: sing.append(('posdim chart', sx, sy, I.dimension())); continue
            # remove base points (H1 = H2 = 0), where l is undetermined
            J = I.saturation(R.ideal([H1, H2]))[0]
            Is = S.ideal([S(g) for g in J.gens()] + [S(H1) + l*S(H2)])
            E = Is.elimination_ideal([x, y]).gens()
            sing.append(('chart', sx, sy, [e.factor() for e in E]))
    save(sing, cache)
    print('PENCIL', A, out, flush=True)
    for s in sing: print('   ', s, flush=True)
    # genus of each singular member.  l in K: exact factorisation (heuristic algorithm, but a nontrivial factorisation
    # is certified by expansion; an 'irreducible' answer is then confirmed by the genus computation / mod p check).
    # l of degree > 1 over K: reduce at a prime above p (zeta10 -> zp); if the reduced member is absolutely irreducible
    # (factor over GF(q^3), q = field of l-bar; components would have bidegree (3/k,3/k)) and has genus >= 1, the member
    # is not rational (P^1 cannot dominate a curve of genus >= 1).
    from sage.all import proof, GF
    p = int(sys.argv[3]) if len(sys.argv) > 3 else 31; Fp = GF(p); zp = [a for a in Fp if a != 0 and a.multiplicative_order() == 10][0]
    def red(c): return Fp(c.polynomial().change_ring(Fp)(zp))
    Rp = PolynomialRing(Fp, 'x,y')
    def redpoly(G): return Rp({e: red(c) for e, c in G.dict().items()})
    seen = set()
    for s in sing:
        if s[0] != 'chart': continue
        for e in s[3]:
            for f, m in e:
                f = f.univariate_polynomial()
                if f.degree() == 0 or f in seen: continue
                seen.add(f)
                if f.degree() == 1:
                    r = f.roots()[0][0]; H = G1 + r*G2
                    with proof.WithProof('polynomial', False): fac = H.factor()
                    if len(fac) > 1 or fac[0][1] > 1:
                        assert fac.expand() == H
                        print('    member l =', r, 'REDUCIBLE (certified)', [(g.degrees(), mm) for g, mm in fac], flush=True)
                    else: print('    member l =', r, 'irreducible?, genus', Curve(H).genus(), flush=True)
                # degree > 1 over K: handled mod p by pencil_modp.py
    # tangential base points, l = oo, higher-degree members: pencil_modp.py
