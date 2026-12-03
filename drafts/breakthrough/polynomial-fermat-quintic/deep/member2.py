#!/home/user/sage-venv/bin/python
# For Galois-fixed survivor classes with h0_p = 1: compute the unique member of |D| over GF(p) (residual of B in the
# k-ic section), decompose it, and for an integral member compute absolute irreducibility and geometric genus of a
# birational plane projection (F_p-irreducible + smooth F_p-point => absolutely irreducible) and singular locus.  Rigour: over C, h0 <= 1; a complex curve C in class D
# specialises to this unique member; if the member is integral (abs. irreducible, reduced) of geometric genus g_p, then
# g(C) >= g_p (delta is upper semicontinuous, p_a constant).  So g_p >= 2 excludes curves of genus <= 1 in class D.
# Usage: member.py survivors.pkl h0file p
import sys, pickle, random
from sage.all import QQ, vector, singular, matrix, GF, PolynomialRing
from h0 import kHminusB, setup, h0, divisor_ideal
surv = pickle.load(open(sys.argv[1], 'rb')); h0s = [int(l.split('=')[-1]) for l in open(sys.argv[2]) if l.startswith('n ')]
p = int(sys.argv[3]); R, U, L, Fq = setup(p)
singular.lib('normal.lib'); singular.lib('absfact.lib')
done = set()
P = pickle.load(open('perms.pkl', 'rb'))
def act(pm, w):
    u = [0]*75
    for s in range(75): u[pm[s]] = w[s]
    return tuple(u)
random.seed(1)
# exact known irreducible curves (37-coordinates): lines, conics, elliptic quartics (exact, aut.py), plane quartics H - L
import re
from sage.all import load, MixedIntegerLinearProgram
M_, h_, T_, _, _ = load('../ns.sobj')
Xl = (M_.change_ring(QQ).inverse() * T_.change_ring(QQ)); hx_ = M_.change_ring(QQ).inverse() * vector(QQ, h_)
known = [('L%d' % s_, Xl.column(s_)) for s_ in range(75)]
known += [('Q%d' % k_, vector(QQ, [int(a) for a in re.findall(r'-?\d+', l.split(' x ')[1])])) for k_, l in enumerate([l for l in open('../classes_n2.txt') if l.startswith('CAND')])]
Tq = T_.change_ring(QQ); piv = Tq.pivots(); Tb = Tq.matrix_from_columns(piv)
known += [('E%d' % k_, Tb.solve_left(vector(QQ, [wv[k] for k in piv]))) for k_, wv in enumerate(pickle.load(open('exact_elliptic_all.pkl', 'rb')))]
known += [('H-L%d' % s_, hx_ - Xl.column(s_)) for s_ in range(75)]
def known_decomposition(xf):
    mi = MixedIntegerLinearProgram(maximization=False, solver='HiGHS')
    a = mi.new_variable(integer=True, nonnegative=True)
    for r_ in range(37): mi.add_constraint(sum(known[c][1][r_]*a[c] for c in range(len(known))) == xf[r_])
    mi.set_objective(sum(a[c] for c in range(len(known))))
    try: mi.solve()
    except Exception: return None
    sol = [(known[c][0], int(round(mi.get_values(a[c])))) for c in range(len(known)) if round(mi.get_values(a[c])) > 0]
    assert sum(m*known[[k[0] for k in known].index(nm)][1] for nm, m in sol) == vector(QQ, xf)
    return sol
for (n, pa, s, w, xf), hh in zip(surv, h0s):
    if hh != 1 or tuple(w) in done: continue
    done |= {act(pm, tuple(w)) for pm in P['perm'].values()}       # S4-orbit: same answer by symmetry
    kk, ee = kHminusB(xf); hh2, J = h0(R, U, L, Fq, kk, ee)
    Jk = [g for g in J.groebner_basis() if g.degree() <= kk]
    # degree-k part of J is 1-dimensional: take any element of degree exactly k (multiply lower ones up if needed)
    from itertools import product
    cand = [g * m for g in Jk for m in (R.monomial(*a) for a in product(range(kk+1), repeat=4) if sum(a) == kk - g.degree())]
    G = [g for g in cand if g.reduce([Fq]) != 0][0]
    I = R.ideal([G, Fq]).quotient(J).saturation(R.ideal(U))[0]
    hp = I.hilbert_polynomial()
    comps = I.minimal_associated_primes()
    info = [(c.hilbert_polynomial()) for c in comps]
    rad = I.radical(); hpr = rad.hilbert_polynomial()
    line = "n %d pa %d D2 %d k %d: member HP %s, components HP %s, radical HP %s" % (n, pa, s, kk, hp, info, hpr)
    if not (len(comps) == 1 and hp == hpr):
        dec = known_decomposition(xf)
        line += ' | D = sum of known exact curves: %s' % (dec,)
    if len(comps) == 1 and hp == hpr:
        # birational plane projection
        for trial in range(3):
            A = matrix(GF(p), 4, 4, lambda i, j: GF(p).random_element())
            if A.det() != 0: break
        Rv = PolynomialRing(GF(p), 'v0,v1,v2,v3', order='lex'); V = Rv.gens()
        sub = [sum(A[i, j]*V[j] for j in range(4)) for i in range(4)]
        Iv = Rv.ideal([g(*sub) for g in I.gens()])
        el = Iv.elimination_ideal([V[3]])
        f = min([g for g in el.gens() if g != 0], key=lambda g: g.degree())
        Rp = PolynomialRing(GF(p), "x,y,z")
        f2 = Rp(f(Rp.gen(0), Rp.gen(1), Rp.gen(2), 0))
        line += ' | plane model degree %d' % f2.degree()
        # singular locus of the space curve (locally planar on the smooth surface F): I + 2x2 minors of the Jacobian
        Jm = matrix([[g.derivative(u) for u in U] for g in I.gens()])
        Sing = (I + R.ideal(Jm.minors(2))).saturation(R.ideal(U))[0]
        line += ' | singular locus HP %s, its radical HP %s (0 => smooth, geometric genus = pa = %d; equal => reduced: tau = 1 at each point, ordinary nodes, delta = HP)' % (Sing.hilbert_polynomial(), Sing.radical().hilbert_polynomial(), pa)
        # absolute irreducibility: a GF(p)-rational point that is not in Sing (an F_p-irreducible curve that splits over
        # an extension has all its F_p-points on >= 2 conjugate components, hence singular)
        pt = None
        for al in GF(p):
            Z = (I + R.ideal([U[0] - al*U[3]])).saturation(R.ideal(U))[0]
            R3 = PolynomialRing(GF(p), 'w0,w1,w2'); W = R3.gens()
            Za = R3.ideal([g(W[0], W[1], W[2], 1) for g in Z.gens()])
            if Za.dimension() != 0: continue
            for P_ in Za.variety():
                q = [P_[W[0]], P_[W[1]], P_[W[2]], 1]
                if not all(g(*q) == 0 for g in Sing.gens()): pt = q; break
            if pt: break
        line += ' | smooth GF(p)-point %s => absolutely irreducible' % (pt,) if pt else ' | NO smooth GF(p)-point found'
    print(line, flush=True)
