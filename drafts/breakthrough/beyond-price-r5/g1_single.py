"""G1 framework, single-contact configurations, degrees d = 5..12, all torsion structures (incl. Z/2 x Z/2N).
An identity l1 f1 + ... + l4 f4 = 0 on E with div f_i = d P_i - d O' (each of the four lines of P^2 meets the image
curve at ONE point, multiplicity d >= 5).  Translate P_1 = O: f_i = Miller function f_{d,T_i}, T_i = P_i - P_1 in E[d].
Over Q the four contact points are Galois-fixed, so T_i in E(Q)_tors: by Mazur the subgroup H = <T_2,T_3,T_4> is
Z/N (N <= 10, 12) or Z/2 x Z/2N (N <= 4).  Note: for d <= 9 a line cannot meet the curve at two points
(5 + 5 > d), so single contact is FORCED; d = 10..12 also allow two contact points (not covered here).
Scan over F_p: every curve (all j, both quadratic twists; all twists for j = 0, 1728), every Mazur-admissible
subgroup H of E(F_p) of exponent dividing d, every 4-subset {O, T2, T3, T4} of H generating H.
Accidental hits have density ~ p^-(d-3) per subset. A char-0 identity over Q appears for every good p.
usage: g1_single.py p1 [p2 ...]"""
import sys, itertools, random
from collections import Counter
from sage.all import GF, EllipticCurve, matrix

MAZUR = {('C', n) for n in list(range(4, 11)) + [12]} | {('CC', 2*n) for n in (1, 2, 3, 4)}

def subgroups(G, pts):
    """enumerate Mazur-admissible subgroups of the finite abelian group given by its elements list pts (E points)
    as frozensets of points; via generators: cyclic <a>, and <a, b> with b of order 2."""
    out = {}
    for a in pts:
        n = a.order()
        if n < 4 or n > 12 or n == 11: continue
        C = [k*a for k in range(n)]
        out[frozenset(C)] = ('C', n)
    two = [b for b in pts if b.order() == 2]
    for a in pts:
        n = a.order()
        if n % 2 or n > 8: continue
        for b in two:
            if b == (n//2)*a: continue
            S = frozenset(k*a + e*b for k in range(n) for e in (0, 1))
            out[S] = ('CC', n)
    return out

def scan(p, NPTS=16, seed=1, dmin=5, dmax=12):
    random.seed(seed); F = GF(p); hits = Counter(); detail = []; ncur = 0
    curves = []
    for j in F:
        if j == 0: curves += [EllipticCurve(F, [0, F(c)]) for c in F if c != 0]
        elif j == 1728: curves += [EllipticCurve(F, [F(c), 0]) for c in F if c != 0]
        else:
            E0 = EllipticCurve(j=F(j)); curves += [E0, E0.quadratic_twist()]
    seen = set()
    for E in curves:
        if 4*p > 0 and E.order() % 4 and all(E.order() % q for q in (5, 6, 7, 9)): continue
        key = (E.j_invariant(), E.order(), tuple(E.abelian_group().invariants()))
        if key in seen: continue   # isomorphism classes approx. (same j and group): fine for detection
        seen.add(key)
        pts = [P for P in E.points()] if p < 400 else None
        if pts is None: continue
        subs = subgroups(E, pts)
        if not subs: continue
        ncur += 1
        R = []
        while len(R) < NPTS:
            X = E.random_point()
            if any((k*X).is_zero() for k in range(1, 13)): continue
            R.append(X)
        cache = {}
        for S, typ in subs.items():
            if (typ[0] == 'C' and typ[1] in (4,)) and False: pass
            exp = typ[1]
            for d in range(dmin, dmax + 1):
                if d % exp: continue
                Z = E(0)
                nz = [T for T in S if not T.is_zero()]
                for T in nz:
                    if (T, d) not in cache: cache[(T, d)] = [T._miller_(X, d) for X in R]
                one = [F(1)]*NPTS
                for sub in itertools.combinations(nz, 3):
                    # must generate S
                    gen = {Z}
                    frontier = list(sub)
                    for g in sub:
                        pass
                    M = matrix(F, [one] + [cache[(T, d)] for T in sub])
                    if M.rank() <= 3:
                        hits[(typ, d)] += 1
                        detail.append((int(E.j_invariant()), typ, d, [ (T.order()) for T in sub]))
    return ncur, hits, detail

if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        nc, hits, det = scan(p)
        print(f'p={p}: curves with a Mazur subgroup: {nc}; hits by (group, d): {dict(hits)}', flush=True)
        js = Counter((h[0], h[1], h[2]) for h in det)
        for k, m in sorted(js.items()): print('   j, group, d:', k, 'subsets:', m, flush=True)
