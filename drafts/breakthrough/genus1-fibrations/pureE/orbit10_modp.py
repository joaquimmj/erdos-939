"""d=10, E with rational 5-torsion T (Tate form b=c=t). Base function h_a=(x-a)^5 (divisor 5(P_a)+5(-P_a)), orbit
H_k = A^k h_a (divisors translated by kT). Any 4 of H_0..H_4 are dependent iff rank{H_k} <= 3 (Fourier + Chebotarev, 5 prime).
Scan (t,a) in F_p^2 for rank <= 3, evaluating H_k(P) = (x(P+kT)-a)^5 * f_{5,-kT}(P)^2 (Miller functions)."""
import sys, random
from sage.all import Integer, GF, EllipticCurve, PolynomialRing, matrix, gcd
p = int(sys.argv[1]); k = GF(p); Ra = PolynomialRing(k, 'a'); A = Ra.gen()
random.seed(1); sols = []
for tv in range(1, p):
    t = k(tv); b = c = t
    try: E = EllipticCurve(k, [1 - c, -b, -b, 0, 0])
    except ArithmeticError: continue
    T = E(0, 0)
    tors = [T*j for j in range(5)]
    pts = []
    while len(pts) < 9:
        P = E.random_point()
        if any((P + kk*T).is_zero() or (P - S).is_zero() for kk in range(5) for S in tors): continue
        if any(((P + kk*T)) in tors for kk in range(5)): continue
        if any((P - Q2 - kk*T).is_zero() or (P + Q2 - kk*T).is_zero() for Q2 in pts for kk in range(5)): continue
        pts.append(P)
    rows = []
    for P in pts:
        row = []
        for kk in range(5):
            Q = P + kk*T
            phi = k(1) if kk == 0 else (-kk*T)._miller_(P, Integer(5))**2
            row.append((Q[0] - A)**5 * phi)
        rows.append(row)
    M = matrix(Ra, rows)
    g = Ra(0)
    for r0 in [(0,1,2,3),(1,2,3,4),(2,3,4,5),(3,4,5,6),(0,2,4,6),(5,6,7,8),(1,3,5,7)]:
        for cols in [(0,1,2,3),(1,2,3,4),(0,2,3,4),(0,1,3,4),(0,1,2,4)]:
            g = gcd(g, M.matrix_from_rows_and_columns(list(r0), list(cols)).det())
            if g.degree() <= 0: break
        if g.degree() <= 0: break
    if g == 0: print('t', tv, 'IDENTICALLY rank<=3', flush=True); continue
    if g.degree() > 0:
        rts = g.roots(); sols.append((tv, rts)); print('t', tv, 'a-roots', rts, flush=True)
print('p', p, 'solutions', len(sols))
