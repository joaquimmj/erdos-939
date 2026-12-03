"""j-invariants of all h=2 symmetric solutions (S1 cases (1,1),(1,2),(2,2); S2 k=1,2): factor the polynomial satisfied by j.
A Q-form with irrational symmetry centre needs j in Q (E defined over Q)."""
from sage.all import QQ, PolynomialRing, matrix, binomial
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 1"))
T = PolynomialRing(QQ, ['m1', 'm3', 'b'], order='lex')
U = PolynomialRing(QQ, ['bb', 'jj']); bb, jj = U.gens()
def jpoly(pb):
    pb = U(pb.subs(b=bb)) if False else pb
    Z = PolynomialRing(QQ, 'z'); z = Z.gen()
    f = Z(pb.univariate_polynomial()(z))
    num = (z**4 - 12*z**3 + 14*z**2 + 12*z + 1)**3; den = z**5*(z**2 - 11*z - 1)
    W = PolynomialRing(QQ, ['z', 'w']); zz, w = W.gens()
    r = W(f(zz)).resultant(W(num(zz)) - w*W(den(zz)), zz)
    return r.univariate_polynomial().factor()
def elim_b(I):
    G = I.elimination_ideal([T('m1'), T('m3')]).gens()
    return G[0]
cases = {}
for k1, k3 in [(1, 1), (1, 2), (2, 2)]:
    _, qa = P1_of(k1, m1); _, qc = P1_of(k3, m3)
    M = matrix([[qa[i] for i in range(4)], [qc[i] for i in range(4)]])
    I = T.ideal([T(e) for e in M.minors(2) if e != 0])
    I = I.saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0].saturation(T.ideal([T('m1-m3')]))[0]
    cases[('S1', k1, k3)] = I
for k in (1, 2):
    q0, q1 = P1_of(k, m1); S = q0.parent(); X = S.gen(); B = S.base_ring()
    E3 = q0 - (B(1) - B('b'))*X*q1/2 + B('b')*q1/2
    a = [T(E3[i]) / binomial(5, i) for i in range(6)]
    H = matrix(T, [[a[r + c] for c in range(4)] for r in range(3)])
    I = T.ideal(H.minors(3) + [T('m3')]).saturation(T.ideal([T('b*(b^2-11*b-1)')]))[0]
    cases[('S2', k)] = I
for key, I in cases.items():
    pb = elim_b(I)
    print(key, 'b-poly factors:', [(f.degree(), e) for f, e in pb.factor()], flush=True)
    print('   j-poly factors (deg):', [(f.degree(), f if f.degree() == 1 else '') for f, e in jpoly(pb)], flush=True)
