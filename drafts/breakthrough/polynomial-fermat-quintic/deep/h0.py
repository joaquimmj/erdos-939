#!/home/user/sage-venv/bin/python
# For curve classes D on F (37-coordinates), write D = k H - B with B = sum e_s L_s effective (ILP, minimal k), then
# compute h^0(O_F(D)) = dim { degree-k forms mod F vanishing on the divisor B } over GF(p), p = 1 mod 10.
# Semicontinuity: h^0 over C <= h^0 over GF(p).  So h0_p = 0  =>  D is not effective over C (no curve at all).
# If h0_p = 1, the unique member is computed and returned (its ideal) for genus analysis.
# Usage: h0.py survivors.pkl p [nmax]
import sys, pickle
from sage.all import load, matrix, QQ, ZZ, vector, GF, PolynomialRing, MixedIntegerLinearProgram, binomial, ideal
M, h, T, bQ, idx = load('../ns.sobj')
X = (M.change_ring(QQ).inverse() * T.change_ring(QQ)); hx = M.change_ring(QQ).inverse() * vector(QQ, h)
def kHminusB(xf):
    mi = MixedIntegerLinearProgram(maximization=False, solver='HiGHS')
    e = mi.new_variable(integer=True, nonnegative=True); k = mi.new_variable(integer=True, nonnegative=True)
    for r in range(37):
        mi.add_constraint(k[0]*hx[r] - sum(X[r, s]*e[s] for s in range(75)) == xf[r])
    mi.set_objective(k[0]); mi.solve()
    kk = int(round(mi.get_values(k[0]))); ee = [int(round(mi.get_values(e[s]))) for s in range(75)]
    assert kk*hx - sum(ee[s]*X.column(s) for s in range(75)) == vector(QQ, xf)
    return kk, ee
def setup(p):
    F_ = GF(p); zz = [a for a in F_ if a != 0 and a.multiplicative_order() == 10][0]
    R = PolynomialRing(F_, 'u0,u1,u2,u3', order='degrevlex'); U = R.gens()
    B = [zz**(2*k+1) for k in range(5)]
    pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    L = []
    for P, ((a, b), (c, d)) in enumerate(pairs):
        for i in range(5):
            for j in range(5): L.append(R.ideal([U[a] - B[i]*U[b], U[c] - B[j]*U[d]]))
    Fq = sum(u**5 for u in U)
    return R, U, L, Fq
def divisor_ideal(R, U, L, Fq, ee):
    J = R.ideal([R(1)])
    for s in range(75):
        if ee[s] == 0: continue
        Is = (L[s]**ee[s] + R.ideal([Fq])).saturation(R.ideal(U))[0]
        J = J.intersection(Is)
    return J
def h0(R, U, L, Fq, kk, ee):
    J = divisor_ideal(R, U, L, Fq, ee)
    G = J.groebner_basis()
    # dim of J_k = dim R_k - #standard monomials of degree k
    import itertools
    LT = [g.lm() for g in G]
    std = [m for m in (R.monomial(*a) for a in itertools.product(range(kk+1), repeat=4) if sum(a) == kk)
           if not any(m % l == 0 if False else l.divides(m) for l in LT)]
    dimJ = binomial(kk+3, 3) - len(std)
    dimF = binomial(kk-2, 3) if kk >= 5 else 0
    return dimJ - dimF, J
if __name__ == '__main__':
    surv = pickle.load(open(sys.argv[1], 'rb')); p = int(sys.argv[2]); nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 99
    R, U, L, Fq = setup(p)
    from collections import Counter
    res = []
    for (n, pa, s, w, xf) in surv:
        if n > nmax: continue
        kk, ee = kHminusB(xf)
        hh, J = h0(R, U, L, Fq, kk, ee)
        res.append((n, pa, s, kk, hh))
        print('n', n, 'pa', pa, 'D2', s, 'k', kk, 'sum e', sum(ee), 'h0 mod', p, '=', hh, flush=True)
    print('summary (n, pa, D2, h0_p):', sorted(Counter((n, pa, s, hh) for n, pa, s, kk, hh in res).items()))
