#!/home/user/sage-venv/bin/python
# Exact over K = Q(zeta10): base points of the pencil <G1,G2> where G1, G2 are tangent (or singular), in all 4 charts.
# Members singular at such a point are invisible to pencil2.py's saturated eliminant.  Prints the 0-dim locus.
import sys, ast
from sage.all import CyclotomicField, matrix, PolynomialRing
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
n = int(sys.argv[1]); K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
mons = [(a, c) for a in range(n+1) for c in range(n+1)]
R = PolynomialRing(K, 'x,y'); X, Y = R.gens()
for line in open(sys.argv[2]):
    A = ast.literal_eval(line.split('FAMILY 2 ')[1])
    G1, G2 = [sum(v[m] * X**a * Y**c for m, (a, c) in enumerate(mons)) for v in matrix(K, conds(A)).right_kernel().basis()]
    out = []
    for sx in (0, 1):
        for sy in (0, 1):
            H1, H2 = G1, G2
            if sx: H1, H2 = [R(h.subs(x=1/X) * X**n) for h in (H1, H2)]
            if sy: H1, H2 = [R(h.subs(y=1/Y) * Y**n) for h in (H1, H2)]
            T = R.ideal([H1, H2, H1.derivative(X)*H2.derivative(Y) - H1.derivative(Y)*H2.derivative(X)])
            base = R.ideal([H1, H2])
            out.append((T.dimension(), T.vector_space_dimension() if T.dimension() == 0 else None, base.vector_space_dimension()))
    print('TANG', A, '(dim, length of tangency scheme, #base points with mult) per chart:', out, flush=True)
