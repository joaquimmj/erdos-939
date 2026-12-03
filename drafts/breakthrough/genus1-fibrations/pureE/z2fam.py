"""Pure genus-1 test for E(Q)_tors = Z/2 x Z/2n (n=2,3,4) and powers (d a multiple of the exponent)."""
import sys, itertools
exec(open('torsion_hyperflex.py').read().split("def kubert")[0])
exec("def basis" + open('torsion_hyperflex.py').read().split("def basis")[1].split("def run")[0])
from sage.all import vector, PolynomialRing as PR
def fam(n):
    if n == 2: b = F(t**2 - QQ(1)/16); c = F(0)
    if n == 3: c = F((10 - 2*t)/(t**2 - 9)); b = c + c**2
    if n == 4:
        b = F((2*t - 1)*(t - 1)); c = b/t
    return b, c
def check(n, ds, tsub=None):
    b, c = fam(n)
    if tsub is not None: b, c = b(tsub), c(tsub)
    a = (1 - c, -b, -b, F(0), F(0)); E = EllipticCurve(F, list(a)); T = E(0, 0)
    # 2-torsion: 2y + a1 x + a3 = 0
    X = PR(F, 'X').gen(); y = -(a[0]*X + a[2])/2
    psi = (y**2 + a[0]*X*y + a[2]*y - X**3 - a[1]*X**2)
    fs = psi.numerator().factor() if hasattr(psi, 'numerator') else psi.factor()
    print('n', n, '2-div factors', [f.degree() for f, _ in fs], flush=True)
    roots = [-f[0]/f[1] for f, _ in fs if f.degree() == 1]
    Tn = T*n
    R = [E(r, -(a[0]*r + a[2])/2) for r in roots if r != Tn[0]]
    if not R: print('  no full 2-torsion over Q(t)'); return
    G = [T*k + R[0]*e for k in range(2*n) for e in (0, 1)]
    for d in ds:
        V = []
        for P in G:
            if P.is_zero(): V.append(vector(F, [1] + [0]*(len(basis(d)) - 1)))
            else: V.append(vec(a, (P[0], P[1]), d, d + 2))
        print(f' d={d}: rank all = {matrix(F, V).rank()}', flush=True)
        for S in itertools.combinations(range(1, len(G)), 3):
            M = matrix(F, [V[0]] + [V[k] for k in S]); g = R_(0)
            for m in M.minors(4): g = gcd(g, R_(m.numerator()))
            if g.degree() > 0: print(f'  subset {S}: {factor(g)}', flush=True)
R_ = R
for n, ds in [(2, [8]), (3, [6, 12]), (4, [8])]:
    check(n, ds)
