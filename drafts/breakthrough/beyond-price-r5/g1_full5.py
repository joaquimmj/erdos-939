"""G1 framework, degree 5, FULL 5-torsion (non-cyclic configurations included).
Question: elliptic curve E and four points P_1..P_4 with P_i - P_j in E[5], s.t. the four functions f_i
(div f_i = 5 P_i - 5 P_1 after translating P_1 = O, i.e. Miller functions f_{5,T}) are linearly dependent:
  l1 + l2 f_T2 + l3 f_T3 + l4 f_T4 = 0 on E.
Such an identity on an E/Q of positive rank would give infinitely many r = 5 relations (up to fixed bad primes).
Method: over F_p (p = 1 mod 5), every curve with E[5] in E(F_p); f_T evaluated at 14 random points by Miller;
rank test of every 4-subset {O, T1, T2, T3}. Hits are classified by the AGL(2,F5)-orbit of the 4-subset of F5^2.
A genuine (char 0) solution shows up for every p (at the reductions of its j); accidental hits have density ~1/p^2.
usage: g1_full5.py p1 [p2 ...]"""
import sys, itertools, random
from sage.all import GF, EllipticCurve, matrix, Matrix

def gl2_f5():
    F = GF(5); out = []
    for a, b, c, d in itertools.product(range(5), repeat=4):
        if (a*d - b*c) % 5: out.append((a, b, c, d))
    return out
GL = gl2_f5()

def canon(S):
    """canonical form of a 4-subset of F5^2 up to translations and GL2(F5)"""
    best = None
    for o in S:
        T = [((x - o[0]) % 5, (y - o[1]) % 5) for x, y in S]
        for a, b, c, d in GL:
            U = tuple(sorted(((a*x + b*y) % 5, (c*x + d*y) % 5) for x, y in T))
            if best is None or U < best: best = U
    return best

def collinear_triples(S):
    n = 0
    for A, B, C in itertools.combinations(S, 3):
        if ((B[0]-A[0])*(C[1]-A[1]) - (B[1]-A[1])*(C[0]-A[0])) % 5 == 0: n += 1
    return n

def scan(p, NPTS=14, seed=1):
    random.seed(seed); F = GF(p); hits = []; ncurves = 0
    seen_j = set()
    for j in F:
        if j in seen_j: continue
        seen_j.add(j)
        if j == 0: base = [EllipticCurve(F, [0, F(c)]) for c in F if c != 0]
        elif j == 1728: base = [EllipticCurve(F, [F(c), 0]) for c in F if c != 0]
        else:
            E0 = EllipticCurve(j=F(j)); base = [E0, E0.quadratic_twist()]
        done = set()
        for E in base:
            N = E.order()
            if N % 25: continue
            key = (E.j_invariant(), N)
            if key in done: continue
            G = E.abelian_group()
            inv = G.invariants()
            if len(inv) < 2 or inv[0] % 5: continue   # need E[5] = (Z/5)^2 rational
            done.add(key); ncurves += 1
            g1, g2 = [g.element() for g in G.gens()]
            o1, o2 = g1.order(), g2.order()
            P5 = (o1 // 5) * g1; Q5 = (o2 // 5) * g2
            tors = {(a, b): a*P5 + b*Q5 for a in range(5) for b in range(5) if (a, b) != (0, 0)}
            R = []
            while len(R) < NPTS:
                X = E.random_point()
                if X.is_zero() or (5*X).is_zero(): continue
                R.append(X)
            vec = {(0, 0): [F(1)]*NPTS}
            for k, T in tors.items():
                vec[k] = [T._miller_(X, 5) for X in R]
            keys = sorted(tors)
            for sub in itertools.combinations(keys, 3):
                M = matrix(F, [vec[(0, 0)]] + [vec[s] for s in sub])
                if M.rank() <= 3:
                    S = [(0, 0)] + list(sub)
                    hits.append((int(j), E.a_invariants(), canon(S), collinear_triples(S)))
    return ncurves, hits

from sage.all import EllipticCurve_from_j
if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        nc, hits = scan(p)
        from collections import Counter
        C = Counter((h[2], h[3]) for h in hits)
        print(f'p={p}: curves with full rational 5-torsion: {nc}; dependent 4-subsets: {len(hits)}', flush=True)
        for (cf, ct), m in sorted(C.items(), key=lambda z: -z[1]):
            js = sorted(set(h[0] for h in hits if h[2] == cf))
            print(f'   type {cf} collinear-triples={ct}: {m} subsets, j in {js[:12]}', flush=True)
