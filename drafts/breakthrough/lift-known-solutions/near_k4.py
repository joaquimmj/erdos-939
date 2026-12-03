"""Near-Price identities (hyperbolic orbifold profile (5,5,m)): s = 0, K = 4 setting of search/identities_k4.py,
    T1 + l2 T2 + l3 T3 + l4 T4 = 0,  T_i = t^a_i (t - rho_i)^e_i  (homogeneous degree d),
but exactly ONE root block (the 'defect' root) may carry multiplicities Rd <= e < 5; all other roots e >= 5.
With X = x^5, Y = y^5 such an identity gives a solution whenever x^5 - rho y^5 is ceil(5/Rd_min)-powerful
(Rd = 3,4: squareful; Rd = 2: 3-powerful) -- a curve with finitely many but possibly SMALL points.
Wronskian bound d <= 2 + sum min(a,2) + sum min(b,2) holds as soon as every e >= 2 (same proof).
Mod p Groebner (fast filter); survivors printed with the elimination ideal for exact follow-up.
usage: near_k4.py Rd dmax part nparts [p]   (calibration: Rd = 2 must find (t+1)^2 = t^2 + 2t + 1 at d = 2)"""
import sys, itertools, time
from sage.all import GF, QQ, PolynomialRing, binomial
Rd, dmax, part, nparts = (int(a) for a in sys.argv[1:5]); DMIN = int(__import__("os").environ.get("DMIN", 0))
F = GF(int(sys.argv[5])) if len(sys.argv) > 5 else QQ
P = PolynomialRing(F, 'r2,r3,r4,l2,l3,l4,w'); r2, r3, r4, l2, l3, l4, w = P.gens()
lam = (P(1), l2, l3, l4)
def partitions(s):
    if not s: yield []; return
    for p in partitions(s[1:]):
        for i in range(len(p)): yield p[:i] + [[s[0]] + p[i]] + p[i+1:]
        yield [[s[0]]] + p
def assigns(J):
    """set partitions of the rooted terms J; first block gets root 1 (scaling t), others r2, r3, r4"""
    for blocks in partitions(list(J)):
        blocks.sort(key=min); vals = [P(1), r2, r3, r4][:len(blocks)]
        rho = [P(0)]*4; blk = [None]*4
        for k, (b, v) in enumerate(zip(blocks, vals)):
            for i in b: rho[i] = v; blk[i] = k
        sat = l2*l3*l4
        for i in range(len(vals)):
            sat *= vals[i] if i else 1
            for j in range(i): sat *= vals[i] - vals[j]
        yield tuple(rho), tuple(blk), sat
def coeffs(a, e, rho, d): return [binomial(e, k-a) * (-rho)**(e-(k-a)) if a <= k <= a+e else 0 for k in range(d+1)]
n = cand = 0; t0 = time.time()
for d in range(max(Rd, DMIN), dmax+1):
    opts = [(a, d-a-b) for a in range(d+1) for b in range(d-a+1) if d-a-b >= Rd or d-a-b == 0]
    for idx, pat in enumerate(itertools.combinations_with_replacement(opts, 4)):
        if (idx + d) % nparts != part: continue
        A = [a for a, e in pat]; B = [d-a-e for a, e in pat]
        if min(A) or min(B) or d > 2 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
        if all(e == 0 or e >= 5 for a, e in pat): continue   # pure case = repo (already closed)
        J = [i for i in range(4) if pat[i][1]]
        for roots, blk, sat in assigns(J):
            bad = {blk[i] for i in range(4) if 0 < pat[i][1] < 5}
            if len(J) == 4 and len(set(blk)) == 1: continue  # common root of all four terms
            if len(bad) != 1: continue                     # exactly one defect root
            if any(pat[i] == pat[j] and blk[i] == blk[j] for i in range(4) for j in range(i)): continue  # proportional terms
            V = [coeffs(a, e, rho, d) for (a, e), rho in zip(pat, roots)]
            eqs = [sum(lam[i] * V[i][k] for i in range(4)) for k in range(d+1)]
            I = P.ideal([q for q in eqs if q != 0] + [1 - w*sat]); n += 1
            if not I.is_one():
                cand += 1; print('CANDIDATE d=%d' % d, pat, roots, I.elimination_ideal([w]).gens()[:6], flush=True)
    print(f'Rd={Rd} d={d} part {part}/{nparts}: {n} systems so far, {cand} not excluded, {time.time()-t0:.0f}s', flush=True)
