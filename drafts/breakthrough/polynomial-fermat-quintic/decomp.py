#!/home/user/sage-venv/bin/python
# For candidate classes D (classes3.py output, degree n) with D^2 < 0: an irreducible curve C with C^2 < 0 is the only
# effective divisor in its class, so if D = (sum of lines and conics on F) the class contains no irreducible curve.
# Also: D.Q >= 0 is necessary for every conic Q (the 125 conics, all realised).  Classifies every candidate:
#   'negQ'  : D.Q < 0 for some conic -> excluded;   'decomp' : D is a sum of known lines/conics -> excluded (D^2 < 0);
#   'OPEN'  : neither.   Usage: decomp.py classes_n2.txt classes_nN.txt
import sys, re, itertools
from sage.all import load, matrix, ZZ, QQ, vector
M, h, T, bQ, idx = load('ns.sobj')
X = (M.change_ring(QQ).inverse() * T.change_ring(QQ)).change_ring(ZZ)
lines = [tuple(X.column(s)) for s in range(75)]
def read(f):
    out = []
    for l in open(f):
        if l.startswith('CAND'):
            pa = int(l.split()[2]); s = int(l.split()[4]); x = tuple(int(a) for a in re.findall(r'-?\d+', l.split(' x ')[1]))
            out.append((pa, s, x))
    return out
conics = [c[2] for c in read(sys.argv[1])]
assert len(conics) == 125
Mi = matrix(ZZ, M)
def dot(a, b): return vector(ZZ, a) * Mi * vector(ZZ, b)
add = lambda *v: tuple(sum(t) for t in zip(*v))
curves = {1: set(lines), 2: set(conics)}
# all sums of known curves of total degree d <= 4 (lines, conics)
sums = {0: {tuple([0]*37)}}
for d in range(1, 7):
    S = set()
    for k in (1, 2):
        if d - k >= 0:
            for a in sums[d-k]:
                for c in curves[k]: S.add(add(a, c))
    sums[d] = S
    if d >= 3: break
from collections import Counter
res = Counter(); opens = []
Cm = matrix(ZZ, conics).transpose()
raw = [l for l in open(sys.argv[2]) if l.startswith('CAND')]
openlines = []
for (pa, s, x), line in zip(read(sys.argv[2]), raw):
    xv = vector(ZZ, x); n = xv * Mi * vector(ZZ, lines[0]) * 0 + (xv * vector(ZZ, list(h)))
    if min(xv * Mi * Cm) < 0: res[(pa, 'negQ')] += 1; continue
    n = int(n); sub = lambda a, b: tuple(u - v for u, v in zip(a, b))
    dec = any(sub(x, c) in sums.get(n - k, ()) for k in (1, 2) for c in curves[k]) if n - 2 <= 3 else None
    if s < 0 and dec: res[(pa, 'decomp')] += 1; continue
    res[(pa, 'OPEN')] += 1; opens.append((pa, s, x)); openlines.append(line)
print(dict(res))
open(sys.argv[2].replace('classes', 'open'), 'w').writelines(openlines)
