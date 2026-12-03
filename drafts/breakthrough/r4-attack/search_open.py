"""For each OPEN triple (A, B, C) of fermat4.py: enumerate the points of the quartic Q1 (A x^4 + B y^4 = C w^2) that come from
E_k(Q) points of canonical height <= H (lattice enumeration with qfminim over a basis saturated by Sage), and keep those
where w is a rational square (=> a point of F: A x^4 + B y^4 = C z^4).  Search only (not a proof of completeness): the
basis is saturated (Sage saturation, all primes) and rank proved (ellrank lo == hi) when reported so.
usage: search_open.py IN.jsonl H"""
import sys, json
from fractions import Fraction
from math import gcd
import cypari2
pari = cypari2.Pari(); pari.allocatemem(600 * 10**6)
from sage.all import EllipticCurve, QQ
sys.path.insert(0, '.')
from fermat4 import ff4, is_rat_power, factor

def pts_F(A, B, C, H):
    a, b, c = A, B, C
    alpha, beta = a * c, b * c; k = alpha * beta; kk, s = ff4(k)
    E = pari.ellinit([0, 0, 0, kk, 0]); R = pari.ellrank(E); lo, hi = int(R[0]), int(R[1])
    Es = EllipticCurve(QQ, [kk, 0])
    gens = [Es([QQ(str(P[0])), QQ(str(P[1]))]) for P in R[3]]
    sat = True
    if gens:
        try: gens = Es.saturation(gens)[0]
        except Exception: sat = False
    gens = list(gens)
    tors = list(Es.torsion_points())
    r = len(gens); found = set(); maxlog = 0; npts = 0
    if r == 0: vl = [[]]
    else:
        Hm = Es.height_pairing_matrix(gens)
        M = pari.matrix(r, r, [float(Hm[i, j]) for i in range(r) for j in range(r)])
        V = pari.qfminim(M, H, 10**6, 2)
        vl = [[0] * r] + [[int(x) for x in V[2][j]] for j in range(len(V[2]))]
        vl += [[-x for x in v] for v in vl[1:]]
    for n in vl:
        P0 = sum((ni * G for ni, G in zip(n, gens)), Es(0))
        for T in tors:
            P = P0 + T
            if P.is_zero() or P[0] == 0: continue
            npts += 1
            X = Fraction(str(P[0] * s**2)); u2 = X / alpha
            if not is_rat_power(u2, 2): continue
            u = Fraction(int(pari.sqrtint(u2.numerator)), int(pari.sqrtint(u2.denominator)))
            x, y = u.numerator, u.denominator
            maxlog = max(maxlog, len(str(max(x, y))))
            z4 = Fraction(A * x**4 + B * y**4, C)
            if is_rat_power(z4, 4):
                z = int(pari.sqrtnint(z4.numerator, 4))
                assert z4.denominator == 1 and A * x**4 + B * y**4 == C * z**4
                ok = all(x % p == 0 for p, _ in factor(A)) and all(y % p == 0 for p, _ in factor(B)) and all(z % p == 0 for p, _ in factor(C))
                found.add((x, y, z, ok))
    return dict(rank=(lo, hi), r=r, saturated=sat, nE=npts, max_digits_xy=maxlog, F_points=sorted(found))

if __name__ == '__main__':
    H = float(sys.argv[2])
    for l in open(sys.argv[1]):
        j = json.loads(l)
        if j['status'] != 'open': continue
        res = pts_F(j['A'], j['B'], j['C'], H)
        print(j['A'], j['B'], j['C'], res, flush=True)
        if any(p[3] for p in res['F_points']): print('!!! 4-POWERFUL CANDIDATE', j, res, flush=True)
