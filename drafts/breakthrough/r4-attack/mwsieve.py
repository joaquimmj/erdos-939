"""Mordell-Weil sieve closing OPEN triples of fermat4.py:  F_{A,B,C}: A x^4 + B y^4 = C z^4.

A coprime r=4 solution with fourth-power-free parts (A, B, C) is a primitive point of F with x, y, z pairwise coprime and
rad(A) | x, rad(B) | y, rad(C) | z.  Quotient Q = (a, b, c) in {(A,B,C) u=x/y, (C,-A,B) u=z/x, (C,-B,A) u=z/y}:
   a u^4 + b = c * (lifted 4th power)  [ (A u^4+B)/C = (z/y)^4,  (C u^4-A)/B = (y/x)^4,  (C u^4-B)/A = (x/y)^4 ].
Map u -> P = (alpha u^2, alpha u v) on E: Y^2 = X^3 + k X, alpha = a c, beta = b c, k = alpha beta (EXACT model, no
fourth powers removed), v^2 = alpha u^4 + beta.  Necessary conditions on P = sum n_i G_i + t  (MW basis G, torsion t):
 (D) delta(P) = alpha in Q*/Q*^2 (2-descent map, delta(T) = k for T = (0,0));
 (Pa) p | a  => p | numerator of u   <=> P + T in E_1(Q_p)   (X(P+T) = k / X(P));
 (Pb) p | b  => p | denominator of u <=> P in E_1(Q_p)       (E_1 = {v_p(X) < 0} u {O}, a subgroup for this integral model);
 (G)  good l (l not | 2 a b c): P mod l: O -> a/c, X=0 -> b/c, else X/alpha a square and (a u^4 + b)/c in F_l^4 u {0}.
Each condition depends on n modulo some e (exponent of the image group); the sieve keeps the set S of n mod M passing
all conditions applied; S empty for every t  =>  F has no point with the 4-powerful divisibility conditions.
Soundness needs: rank proved (ellrank lo == hi), basis saturated (Sage, all primes), exact torsion.  Points with
x y z = 0 satisfy every congruence condition, so triples having them (only (1, B, 1)) cannot be closed this way.
usage: mwsieve.py IN.jsonl OUT.jsonl [start] [end]"""
import sys, json, time, itertools
from math import gcd
from fractions import Fraction
import cypari2
pari = cypari2.Pari(); pari.allocatemem(400 * 10**6)
from sage.all import EllipticCurve, QQ, GF, primes, lcm, ZZ

import os
LIM = int(float(os.environ.get('LIM', 3e5)))
NPRIMES = int(os.environ.get('NPRIMES', 60))

def sqf(n):  # squarefree part of a nonzero rational, as signed int
    n = QQ(n); m = n.numerator() * n.denominator()
    return int(ZZ(m).squarefree_part())

def model(a, b, c):
    alpha, beta = a * c, b * c; k = alpha * beta
    E = EllipticCurve(QQ, [k, 0])
    R = pari.ellrank(pari.ellinit([0, 0, 0, k, 0])); lo, hi = int(R[0]), int(R[1])
    gens = [E([QQ(str(P[0])), QQ(str(P[1]))]) for P in R[3]]
    if gens: gens = list(E.saturation(gens)[0])   # full saturation (Sage default: all primes up to the proven bound)
    gens = [g for g in gens if not g.is_zero()]
    if len(gens) != lo: return None
    if lo != hi: return dict(E=E, gens=gens, proved=False)
    return dict(E=E, gens=gens, proved=True, tors=list(E.torsion_points()), alpha=alpha, beta=beta, k=k)

def padic_pt(P, p, N=60):
    if P.is_zero(): return pari('[0]')
    return pari(f'[{P[0]}+O({p}^{N}), {P[1]}+O({p}^{N})]')

def in_E1(Pp, p):
    return len(Pp) == 1 or int(pari.valuation(Pp[0], p)) < 0

def bad_condition(m, p, tau_is_T, t):
    """returns (e, test) or None:  test(n) <=> sum n_i G_i + t + tau in E_1(Q_p)."""
    Ep = pari.ellinit([0, 0, 0, m['k'], 0])
    G = [padic_pt(g, p) for g in m['gens']]
    off = m['E'](0) + t + (m['E']((0, 0)) if tau_is_T else m['E'](0))
    O = padic_pt(off, p)
    orders, mults = [], []
    for g in G:
        L = [pari('[0]')]; Q = pari('[0]'); o = None
        for j in range(1, 40 * p + 65):
            Q = pari.elladd(Ep, Q, g)
            if in_E1(Q, p): o = j; break
            L.append(Q)
        if o is None: return None
        orders.append(o); mults.append(L)
    e = int(lcm(orders))
    def test(n):
        Q = O
        for i, ni in enumerate(n): Q = pari.elladd(Ep, Q, mults[i][ni % orders[i]])
        return in_E1(Q, p)
    return e, test

def good_condition(m, l, a, b, c, t):
    E = m['E']; El = E.change_ring(GF(l)); F = GF(l)
    def red(P):
        if P.is_zero() or P[0].denominator() % l == 0: return El(0)
        return El(F(P[0]), F(P[1]))
    g = [red(G) for G in m['gens']]; tl = red(t)
    e = int(El.abelian_group().exponent())
    alpha = F(m['alpha']); A, B, C = F(a), F(b), F(c)
    q4 = (l - 1) // gcd(4, l - 1)
    is4 = lambda v: v == 0 or v ** q4 == 1
    def adm(P):
        if P.is_zero(): return is4(A / C)
        X = P[0]
        if X == 0: return is4(B / C)
        u2 = X / alpha
        if not u2.is_square(): return False
        return is4((A * u2**2 + B) / C)
    def test(n):
        Q = tl
        for gi, ni in zip(g, n): Q += ni * gi
        return adm(Q)
    return e, test

def delta_condition(m, t):
    k, alpha = m['k'], m['alpha']
    d = lambda P: 1 if P.is_zero() else (sqf(k) if P[0] == 0 else sqf(P[0]))
    dg = [d(G) for G in m['gens']]; dt = d(t); target = sqf(alpha)
    def test(n):
        v = dt
        for di, ni in zip(dg, n):
            if ni % 2: v = sqf(v * di)
        return v == target
    return 2, test

def sieve(conds, r):
    M, S = 1, [tuple([0] * r)]
    pending = list(conds); used = 0
    while pending and S:
        best = min(pending, key=lambda ce: (lcm(M, ce[0]) // M) ** r)
        e, test = best
        M2 = int(lcm(M, e)); f = M2 // M
        if len(S) * f ** r > LIM: break
        pending.remove(best); used += 1
        cache = {}; S2 = []
        for s in S:
            for j in itertools.product(range(f), repeat=r):
                n = tuple(si + M * ji for si, ji in zip(s, j))
                key = tuple(x % e for x in n)
                if key not in cache: cache[key] = test(key)
                if cache[key]: S2.append(n)
        M, S = M2, S2
    return S, M, used

def try_quotient(a, b, c, nprimes=None):
    nprimes = nprimes or NPRIMES
    m = model(a, b, c)
    if m is None: return 'nomodel'
    if not m['proved']: return 'rank_unproved'
    r = len(m['gens'])
    for t in m['tors']:
        conds = [delta_condition(m, t)]
        for p, _ in ZZ(abs(a)).factor():
            bc = bad_condition(m, int(p), True, t)
            if bc: conds.append(bc)
        for p, _ in ZZ(abs(b)).factor():
            bc = bad_condition(m, int(p), False, t)
            if bc: conds.append(bc)
        cnt = 0
        for l in primes(3, 20000):
            if (2 * a * b * c * m['k']) % l == 0: continue
            conds.append(good_condition(m, int(l), a, b, c, t)); cnt += 1
            if cnt >= nprimes: break
        S, M, used = sieve(conds, r)
        if S: return f'survive r={r} t={t.xy() if not t.is_zero() else "O"} M={M} |S|={len(S)} used={used}'
    return 'EMPTY'

if __name__ == '__main__':
    rows = [json.loads(l) for l in open(sys.argv[1])]
    rows = [j for j in rows if j['status'] == 'open']
    lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0; hi = int(sys.argv[4]) if len(sys.argv) > 4 else len(rows)
    out = open(sys.argv[2], 'a'); t0 = time.time()
    for j in rows[lo:hi]:
        A, B, C = j['A'], j['B'], j['C']; res = []
        for q in ((A, B, C), (C, -A, B), (C, -B, A)):
            try: s = try_quotient(*q)
            except Exception as ex: s = f'error {ex!r}'[:200]
            res.append(s)
            if s == 'EMPTY': break
        status = 'closed' if res[-1] == 'EMPTY' else 'unresolved'
        out.write(json.dumps(dict(A=A, B=B, C=C, status=status, quotients=res)) + '\n'); out.flush()
        print(A, B, C, status, res, f'{time.time()-t0:.0f}s', flush=True)
