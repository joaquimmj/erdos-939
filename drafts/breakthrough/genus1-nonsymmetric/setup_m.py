"""Generalisation of setup.py/gen.py to zero multiplicity m (d = 2m, every term has divisor m*A_i, A_i of degree 2):
four-term relations of sections of a degree-2m bundle whose zeros all have order m (or 2m).  For m = 6 the values are
6-powerful (hence 5-powerful); this is the 'G1 contact type (6,6)' case of completeness-critic/CRITIC_wave1.md.
Over Q: [A_i] - [A_j] in E(Q)[m]; over Qbar translate so that sum(A_i) = g_i in G = the rational torsion group used.
  g = O : s = (x - a)^m                              (a = oo: s = 1)
  g != O: s = N^m psi_g / (x - x_g)^m,  N in L(3O) vanishing at -g,  div psi_g = m g - m O.
Families (parameter t, all a_i in Q[t]; G = list of torsion points over Q(t)):
  Z6   : Tate normal form, b = c + c^2, c = t      (Kubert)
  Z3   : y^2 + x y + t y = x^3                     (every (E, P of order 3) with a1 != 0; a1 = 0 is j = 0, separate)
  Z3j0 : y^2 + y = x^3                             (no parameter)
  Z2   : y^2 = x^3 + t x^2 + x                     (every (E, P of order 2) over Qbar)
  Z2Z2 : y^2 = x (x - 1)(x - t)                    (Legendre)
  Z5   : Tate normal form b = c = t (sanity check against gen.py, m = 5)
"""
import os
from sage.all import QQ, PolynomialRing, FractionField, PowerSeriesRing, matrix, EllipticCurve, lcm, gcd

Rt = PolynomialRing(QQ, 't'); t = Rt.gen(); Kt = FractionField(Rt)

def family(name):
    if name == 'Z6': c = t; b = c + c**2; a = [1 - c, -b, -b, 0, 0]; gens = [(0, 0)]
    elif name == 'Z5': a = [1 - t, -t, -t, 0, 0]; gens = [(0, 0)]
    elif name == 'Z3': a = [1, 0, t, 0, 0]; gens = [(0, 0)]
    elif name == 'Z3j0': a = [0, 0, 1, 0, 0]; gens = [(0, 0)]
    elif name == 'Z2': a = [0, t, 0, 1, 0]; gens = [(0, 0)]
    elif name == 'Z2Z2': a = [0, -(1 + t), 0, t, 0]; gens = [(0, 0), (1, 0)]
    else: raise ValueError(name)
    E = EllipticCurve(Kt, [Kt(c) for c in a])
    G = [E(0)]
    for g in gens:
        P = E(g); new = []
        for Q in G:
            R = Q + P
            while R not in G and R not in new:
                new.append(R); R = R + P
        G += new
        # close under the group
    changed = True
    while changed:
        changed = False
        for P in list(G):
            for Q in list(G):
                if P + Q not in G: G.append(P + Q); changed = True
    return a, E, G

def disc_factor(name):
    a, E, G = family(name)
    D = E.discriminant(); return Rt(D.numerator()) * Rt(D.denominator())

def psi(a, P, m):
    """coefficients (over Q(t)) of the function in L(mO) with divisor m P - m O, in the monomial basis x^i y^j, 2i+3j <= m"""
    a1, a2, a3, a4, a6 = [Kt(c) for c in a]
    x0, y0 = Kt(P[0]), Kt(P[1])
    S = PowerSeriesRing(Kt, 'u', default_prec=m + 2); u = S.gen()
    F = lambda X, Y: Y**2 + a1*X*Y + a3*Y - X**3 - a2*X**2 - a4*X - a6
    two_torsion = (2*y0 + a1*x0 + a3) == 0
    if not two_torsion:
        X = x0 + u; Y = S(y0)
        for _ in range(m + 3):
            Y = (Y - F(X, Y)/(2*Y + a1*X + a3)).add_bigoh(m + 2)
    else:
        Y = y0 + u; X = S(x0)
        for _ in range(m + 3):
            dF = -(3*X**2 + 2*a2*X + a4 - a1*Y)
            X = (X - F(X, Y)/dF).add_bigoh(m + 2)
    mons = [(i, j) for j in (0, 1) for i in range(m + 1) if 2*i + 3*j <= m]
    M = matrix(Kt, [[(X**i * Y**j)[k] for k in range(m)] for (i, j) in mons]).transpose()
    ker = M.right_kernel().basis(); assert len(ker) == 1, (P, len(ker))
    v = ker[0]; den = lcm([c.denominator() for c in v]); v = [Rt(c*den) for c in v]
    g = gcd(v); return mons, [c//g for c in v]

def red(f, x, y, a):
    a1, a2, a3, a4, a6 = a
    rep = -a1*x*y - a3*y + x**3 + a2*x**2 + a4*x + a6
    while f.degree(y) >= 2:
        out = f.parent()(0)
        for mo, c in zip(f.monomials(), f.coefficients()):
            e = mo.degree(y); mx = mo // (y**e)
            out += c * mx * y**(e % 2) * rep**(e // 2)
        f = out
    return f

def s_vec(name, m, gi, param, Rg, cache={}):
    """coordinate vector of the term for class G[gi] (index into family G) with affine parameter param (or None = oo)"""
    a0, E, G = family(name)
    x = Rg('x'); y = Rg('y')
    conv = lambda c: Rg(str(Rt(c))) if Kt(c).denominator() == 1 else None
    a = [Rg(str(c)) for c in a0]
    P = G[gi]
    if P.is_zero():
        f = (x - param)**m if param is not None else Rg(1)
    else:
        xg, yg = Kt(P[0]), Kt(P[1]); mP = -P; xm, ym = Kt(mP[0]), Kt(mP[1])
        for c in (xg, yg, xm, ym): assert c.denominator() == 1, 'non-polynomial torsion coordinates'
        xg, yg, xm, ym = [Rg(str(Rt(c))) for c in (xg, yg, xm, ym)]
        key = (name, m, gi)
        if key not in cache: cache[key] = psi(a0, P, m)
        mons, co = cache[key]
        ps = sum(Rg(str(c)) * x**i * y**j for (i, j), c in zip(mons, co))
        if param is None: f = ps
        else:
            l = (y - ym) - param*(x - xm)
            F = red(l**m * ps, x, y, a)
            P0 = F.subs(y=0); Q0 = (F - P0) // y
            assert P0 + y*Q0 == F
            Du = ((x - xg)**m).polynomial(x)
            P1, r1 = P0.polynomial(x).quo_rem(Du); Q1, r2 = Q0.polynomial(x).quo_rem(Du)
            assert r1 == 0 and r2 == 0
            f = Rg(P1(x)) + y*Rg(Q1(x))
    f = red(f, x, y, a)
    D = 2*m; np_ = D//2 + 1; nq = (D - 3)//2 + 1
    vec = [f.coefficient({x: i, y: 0}) for i in range(np_)] + [f.coefficient({x: i, y: 1}) for i in range(nq)]
    assert f == sum(vec[i]*x**i for i in range(np_)) + y*sum(vec[np_+i]*x**i for i in range(nq))
    return vec

def system_m(name, m, pattern, chart):
    gis = list(pattern); inf = [c == '1' for c in chart]
    ms = [f'm{i+1}' for i in range(4) if not inf[i]]
    names = ms + ['l2', 'l3', 'l4', 'z']
    Rg = PolynomialRing(QQ, ['t'] + names + ['x', 'y'])
    for i in range(4):
        for j in range(i + 1, 4):
            if gis[i] == gis[j] and inf[i] and inf[j]: return None
    vecs = [s_vec(name, m, gis[i], None if inf[i] else Rg(f'm{i+1}'), Rg) for i in range(4)]
    lam = [Rg(1), Rg('l2'), Rg('l3'), Rg('l4')]
    eqs = [sum(lam[i]*vecs[i][c] for i in range(4)) for c in range(len(vecs[0]))]
    eqs = [e for e in eqs if e != 0]
    sat = Rg(str(disc_factor(name))) * Rg('l2')*Rg('l3')*Rg('l4')
    if os.environ.get('EXTRA'): sat *= Rg(os.environ['EXTRA'])
    for i in range(4):
        for j in range(i + 1, 4):
            if gis[i] == gis[j] and not inf[i] and not inf[j]: sat *= Rg(f'm{i+1}') - Rg(f'm{j+1}')
    eqs.append(Rg('z')*sat - 1)
    return names + ['t'], eqs

if __name__ == '__main__':
    for nm in ['Z5', 'Z6', 'Z3', 'Z2', 'Z2Z2']:
        a, E, G = family(nm); print(nm, len(G), [tuple(P) if not P.is_zero() else 'O' for P in G], 'disc', disc_factor(nm).factor())
