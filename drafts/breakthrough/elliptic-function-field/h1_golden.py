"""b = golden ratio root of b^2-b-1: explicit identity sum lam_k f_k = 0 on E_b, exact check, j-invariant, CM test."""
from sage.all import QQ, NumberField, PolynomialRing, EllipticCurve, matrix, vector
x_ = PolynomialRing(QQ, 'X').gen()
K = NumberField(x_**2 - x_ - 1, 'phi'); b = K.gen()
rows = {1: [0, 0, 1, -1, 1], 2: [-b**3, -(b-3)*b**2, (b-1)*b, -2*b, 1], 3: [b**2, -b*(b+2), (b-1)*b, b+1, 1],
        4: [-b, -2*(b-QQ(1)/2), 1, -(b-2), 1]}
M = matrix(K, [rows[k] for k in (1, 2, 3, 4)])
ker = M.left_kernel(); print('left kernel dim', ker.dimension(), ker.basis())
lam = ker.basis()[0]
E = EllipticCurve(K, [1-b, -b, -b, 0, 0]); print(E); print('j =', E.j_invariant(), ' minpoly', E.j_invariant().minpoly())
print('has CM:', E.has_cm())
# exact check of identity in the function field: reduce sum lam_k f_k modulo the curve equation
R = PolynomialRing(K, ['x', 'y']); x, y = R.gens()
F = y**2 + (1-b)*x*y - b*y - x**3 + b*x**2
fs = {k: rows[k][0] + rows[k][1]*x + rows[k][2]*y + rows[k][3]*x**2 + rows[k][4]*x*y for k in rows}
s = sum(lam[i]*fs[k] for i, k in enumerate((1, 2, 3, 4)))
print('identity residue:', s.reduce([F]) if s else 0)
# check divisors: f_k vanish to order 5 at kP : check norm f*f(neg) = c (x - x_k)^5
for k, f in fs.items():
    fneg = f.subs(y=-y - (1-b)*x + b)
    N = (f*fneg).reduce([F])
    print(k, N.factor())
Ebar = E.base_extend(QQ.algebraic_closure()) if False else None
print('conductor norm', E.conductor().norm(), 'rank bounds', E.rank_bounds() if hasattr(E,'rank_bounds') else '')
