"""Write msolve input files for the h=2 genus-1 four-term relation  sum lam_i s_i = 0  (see setup.py).
usage: gen.py PATTERN CHART CHAR OUT     PATTERN like 0011, CHART like 0101 (1 = parameter at infinity), CHAR 0 or prime.
Variables: m1..m4 (affine parameters, omitted when at infinity), l2 l3 l4 (lam_1 = 1), z (saturation), b (last).
Saturation z*b*(b^2-11b-1)*l2*l3*l4 = 1 removes singular fibres and the trivial 2-term pieces (genus-1 abc forbids
3-term relations, so every genuine 4-term relation has all lam_i != 0)."""
import sys, os
GOLD = os.environ.get('GOLD') == '1'
from sage.all import QQ, PolynomialRing
from setup import s_vector

def system(pattern, chart, H=2):
    if H != 2: return system_h(pattern, chart, H)
    ks = [int(c) for c in pattern]; inf = [c == '1' for c in chart]
    ms = [f'm{i+1}' for i in range(4) if not inf[i]]
    names = ms + ['l2', 'l3', 'l4', 'z']
    Rg = PolynomialRing(QQ, ['b'] + names + ['x', 'y'])
    vecs = []
    for i in range(4):
        vecs.append(s_vector(ks[i], None if inf[i] else Rg(f'm{i+1}'), Rg))
    lam = [Rg(1), Rg('l2'), Rg('l3'), Rg('l4')]
    eqs = [sum(lam[i]*vecs[i][c] for i in range(4)) for c in range(10)]
    bb = Rg('b')
    eqs = [e for e in eqs if e != 0]
    sat = bb*(bb**2 - 11*bb - 1)*Rg('l2')*Rg('l3')*Rg('l4')
    if GOLD: sat *= bb**2 - bb - 1   # removes the known positive-dimensional golden family (b irrational anyway)
    for i in range(4):
        for j in range(i+1, 4):
            if ks[i] == ks[j]:
                if inf[i] and inf[j]: return None   # equal terms
                if not inf[i] and not inf[j]: sat *= Rg(f'm{i+1}') - Rg(f'm{j+1}')
    eqs.append(Rg('z')*sat - 1)
    return names + ['b'], eqs

if __name__ == '__main__':
    pat, chart, ch, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    r = system(pat, chart)
    if r is None: print('skip'); sys.exit(0)
    vars_, eqs = r
    with open(out, 'w') as f:
        f.write(','.join(vars_) + '\n' + str(ch) + '\n')
        f.write(',\n'.join(str(e).replace(' ', '') for e in eqs) + '\n')

# ---------------- general h (used for h = 3, d = 15) ----------------
from setup import PTS, chi, _red
EXTRA_SAT = os.environ.get('EXTRA', '')      # e.g. product of the b-polynomials already found for h <= 2
SATR = int(os.environ.get('SATR', '0'))      # which coordinate separates two equal-class terms in the full chart

def _basis(k, H, Rg):
    x = Rg('x'); y = Rg('y')
    if k == 0:
        return [Rg(1), x, y, x**2, x*y, x**3][:H]   # basis of L(H O) (H <= 6)
    x0, y0 = [Rg(str(c)) for c in PTS[(5 - k) % 5]]
    full = [x - x0, y - y0, x**2 - x0**2, x*y - x0*y0, x**3 - x0**3][:H]
    return full

def s_vector_h(k, coeffs, H, Rg):
    """coords of s in L(5H O) (basis x^i, y x^i) for N = sum coeffs_j * basis_j"""
    bb = Rg('b'); x = Rg('x'); y = Rg('y')
    N = sum(c*e for c, e in zip(coeffs, _basis(k, H, Rg)))
    if k == 0:
        f = _red(N**5, x, y, bb)
    else:
        c = [Rg(str(ci)) for ci in chi(k)]
        ch = c[0] + c[1]*x + c[2]*y + c[3]*x**2 + c[4]*x*y
        xk = Rg(str(PTS[k][0]))
        F = _red(N**5 * ch, x, y, bb)
        P0 = F.subs(y=0); Q0 = (F - P0) // y
        assert P0 + y*Q0 == F
        Du = ((x - xk)**5).polynomial(x)
        P1, r1 = P0.polynomial(x).quo_rem(Du); Q1, r2 = Q0.polynomial(x).quo_rem(Du)
        assert r1 == 0 and r2 == 0
        f = _red(Rg(P1(x)) + y*Rg(Q1(x)), x, y, bb)
    D = 5*H
    np_ = D//2 + 1; nq = (D - 3)//2 + 1
    vec = [f.coefficient({x: i, y: 0}) for i in range(np_)] + [f.coefficient({x: i, y: 1}) for i in range(nq)]
    assert f == sum(vec[i]*x**i for i in range(np_)) + y*sum(vec[np_+i]*x**i for i in range(nq))
    return vec

def system_h(pattern, chart, H):
    """chart digit c: first nonzero projective coordinate is c (coords before it are 0, it is 1, later ones free)"""
    ks = [int(c) for c in pattern]; cs = [int(c) for c in chart]
    var = {}
    names = []
    for i in range(4):
        for j in range(cs[i] + 1, H):
            var[(i, j)] = f'u{i+1}{j}'; names.append(f'u{i+1}{j}')
    names += ['l2', 'l3', 'l4', 'z']
    Rg = PolynomialRing(QQ, ['b'] + names + ['x', 'y'])
    vecs = []
    for i in range(4):
        co = [Rg(0)]*cs[i] + [Rg(1)] + [Rg(var[(i, j)]) for j in range(cs[i] + 1, H)]
        vecs.append(s_vector_h(ks[i], co, H, Rg))
    lam = [Rg(1), Rg('l2'), Rg('l3'), Rg('l4')]
    eqs = [sum(lam[i]*vecs[i][c] for i in range(4)) for c in range(len(vecs[0]))]
    eqs = [e for e in eqs if e != 0]
    bb = Rg('b')
    sat = bb*(bb**2 - 11*bb - 1)*Rg('l2')*Rg('l3')*Rg('l4')
    if GOLD: sat *= bb**2 - bb - 1
    if EXTRA_SAT: sat *= Rg(EXTRA_SAT)
    for i in range(4):
        for j in range(i+1, 4):
            if ks[i] == ks[j] and cs[i] == cs[j]:
                free = [jj for jj in range(cs[i] + 1, H)]
                if not free: return None    # identical terms
                jj = free[min(SATR, len(free) - 1)]
                sat *= Rg(var[(i, jj)]) - Rg(var[(j, jj)])
    eqs.append(Rg('z')*sat - 1)
    return names + ['b'], eqs
