"""Pure genus 1, E with rational 4-torsion T (Tate form b=t, c=0). d=16 (so mu = A^4 is automatically a 4th power).
Base h(a) even, all multiplicities >= 5 on E:  kind 'A': (x-a)^5 (x-e)^3  [e = x(2T), mult 6 at 2T, 6 at O]
kind 'B': (x-a)^5 [mult 6 at O]   kind 'C': (x-a)^8.  Orbit H_k = A^k h, k=0..3; rank <= 3 <=> the 4 translates satisfy
a 4-term relation.  H_k(P) = h(P+kT) * f_{4,-kT}(P)^4.  Scan (t, a) in F_p^2."""
import sys, random
from sage.all import Integer, GF, EllipticCurve, PolynomialRing, matrix, gcd
p = int(sys.argv[1]); kind = sys.argv[2]; k = GF(p); Ra = PolynomialRing(k, 'a'); A = Ra.gen()
random.seed(1); sols = []
for tv in range(1, p):
    t = k(tv)
    try: E = EllipticCurve(k, [1, -t, -t, 0, 0])
    except ArithmeticError: continue
    T = E(0, 0)
    if T.order() != 4: continue
    e = (2*T)[0]
    def h(Q):
        x = Q[0]
        if kind == 'A': return (x - A)**5 * (x - e)**3
        if kind == 'B': return (x - A)**5
        if kind == 'C': return (x - A)**8
    tors = [T*j for j in range(4)]
    pts = []; tries = 0
    while len(pts) < 8 and tries < 2000:
        tries += 1
        P = E.random_point()
        if any((P + j*T) in tors for j in range(4)): continue
        if any((P - Q2 - j*T).is_zero() or (P + Q2 - j*T).is_zero() for Q2 in pts for j in range(4)): continue
        pts.append(P)
    if len(pts) < 6: continue
    rows = [[h(P + j*T) * (k(1) if j == 0 else (-j*T)._miller_(P, Integer(4))**4) for j in range(4)] for P in pts]
    M = matrix(Ra, rows); g = Ra(0)
    for r0 in [(0,1,2,3),(1,2,3,4),(2,3,4,5),(0,2,4,5),(1,3,4,5)][:len(pts)-2]:
        g = gcd(g, M.matrix_from_rows(list(r0)).det())
        if g.degree() <= 0 and g != 0: break
    if g == 0: print('t', tv, 'IDENTICALLY', flush=True); continue
    if g.degree() > 0:
        sols.append((tv, g.roots())); print('t', tv, 'a-roots', g.roots(), flush=True)
print('p', p, 'kind', kind, 'solutions', len(sols))
