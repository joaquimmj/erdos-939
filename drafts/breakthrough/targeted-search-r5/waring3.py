"""Which low-cost binary quintics f are sums of three fifth powers of linear forms over Q?
f = l1^5 + l2^5 + l3^5 (coefficients allowed) gives the 4-term identity  l1^5+l2^5+l3^5 = f.
Sylvester: kernel of the 3x4 catalecticant gives the apolar cubic; rational decomposition iff it splits over Q
with distinct roots.  usage: python3 waring3.py Dmax"""
import sys
from sympy import symbols, Poly, binomial, Matrix, Rational, factor_list, expand, roots, factorint
X, Y, t = symbols('X Y t')

def decomp(f):
    p = Poly(expand(f), X, Y); a = [p.coeff_monomial(X**(5-k)*Y**k) / binomial(5, k) for k in range(6)]
    C = Matrix(3, 4, lambda i, j: a[i+j]); ns = C.nullspace()
    out = []
    for h in ns if len(ns) == 1 else []:
        H = sum(h[j]*t**j for j in range(4))
        rs = roots(Poly(H, t), filter='Q')
        if sum(rs.values()) != Poly(H, t).degree() or any(m > 1 for m in rs.values()): continue
        lins = [X + r*Y for r in rs] if Poly(H, t).degree() == 3 else None
        if Poly(H, t).degree() < 3: lins = [X + r*Y for r in rs] + [Y]     # root at infinity -> Y
        lam = symbols('l0:3'); M = expand(sum(l*L**5 for l, L in zip(lam, lins)) - f)
        from sympy import solve
        sol = solve(Poly(M, X, Y).coeffs(), lam, dict=True)
        if sol: out.append([(sol[0][l], L) for l, L in zip(lam, lins)])
    return out, len(ns)

def sqf(n):
    return all(e == 1 for e in factorint(abs(n)).values())

if __name__ == '__main__':
    Dmax = int(sys.argv[1])
    shapes = {'X*Y^2*(X-Y)^2': X*Y**2*(X-Y)**2, 'X^3*Y*(X-Y)': X**3*Y*(X-Y), 'X^2*Y^2*(X-Y)': X**2*Y**2*(X-Y)}
    for D in range(-Dmax, Dmax+1):
        if D in (0, 1) or not sqf(D): continue
        q = X**2 - D*Y**2
        shapes[f'Y*(X^2-{D}Y^2)^2'] = Y*q**2; shapes[f'Y^3*(X^2-{D}Y^2)'] = Y**3*q
        shapes[f'X*Y*(X^2-{D}Y^2)*...'] = None
    for name, f in shapes.items():
        if f is None: continue
        dec, k = decomp(f)
        if dec: print(name, ' = ', ' + '.join(f'({l})*({L})^5' for l, L in dec[0]), flush=True)
    print('done')
