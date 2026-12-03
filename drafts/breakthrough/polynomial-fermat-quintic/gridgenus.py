#!/home/user/sage-venv/bin/python
# For each candidate class (degree n): take a projection whose grid system has a 1-dim kernel mod p (then the kernel
# over Q(zeta10) is 1-dim too and reduces to it).  The unique G mod p: if it has bidegree (n,n), is absolutely
# irreducible (no factor over GF(p^(n!)) ... we use GF(p^12) for n = 4: components would be conjugate over GF(p^k), k|4,
# we factor over GF(p^4)) and has geometric genus >= 2, then Gamma over C has geometric genus >= 2 (geometric genus
# does not increase under specialisation of an irreducible curve with constant bidegree), so the class carries no
# curve of geometric genus <= 1.  Usage: gridgenus.py openfile n p
import sys, re
from sage.all import GF, matrix, PolynomialRing, Curve
exec(open('gridcheck.py').read().split('from collections import Counter')[0])
Rp = PolynomialRing(Fp, 'x,y'); X, Y = Rp.gens()
F4 = GF(p**4, 'v'); R4 = PolynomialRing(F4, 'x,y')
from collections import Counter
stat = Counter(); left = []
for l in open(sys.argv[1]):
    if not l.startswith('CAND'): continue
    pa = int(l.split()[2])
    w = [int(a) for a in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' '))]
    verdict = None
    for f in range(3):
        A = [w[25*f + 5*i: 25*f + 5*i + 5] for i in range(5)]
        Ker = matrix(Fp, conds(A)).right_kernel()
        if Ker.dimension() != 1: continue
        v = Ker.basis()[0]; G = sum(v[m] * X**a * Y**c for m, (a, c) in enumerate(mons))
        fac = R4(G).factor()
        if G.degrees() != (n, n) or len(fac) > 1 or fac[0][1] > 1:
            verdict = verdict or ('fam%d reducible/lowdeg mod p' % f); continue
        g = Curve(G).genus(); verdict = 'fam%d absirr genus %d' % (f, g)
        if g >= 2: break
    stat[(pa, verdict)] += 1
    if verdict is None or not verdict.endswith(tuple('genus %d' % g for g in range(2, 20))): left.append(l.strip())
print(dict(stat), flush=True)
print('not excluded:', len(left))
for s in left[:3]: print(s[:500])
