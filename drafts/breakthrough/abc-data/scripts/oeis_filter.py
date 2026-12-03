"""Filter OEIS abc data (b-files in data/oeis/) for r-powerful triples / quadruples. Usage: python3 -I scripts/oeis_filter.py data/oeis
A225426: flattened (a,b,c) abc-hits; A130511/A130510: a and c of abc-hits (same order); A376149/A376144/A376143: abcd quadruples
(a=+-1, b, c, d=a+b+c). r-powerful test by sympy.factorint (all numbers here are < 1e20)."""
import sys, os
from sympy import factorint

def bfile(d, a):
    out = []
    for line in open(os.path.join(d, f'b{a}.txt')):
        p = line.split()
        if len(p) == 2 and not line.startswith('#'): out.append(int(p[1]))
    return out

def minexp(n):
    return min(factorint(n).values()) if n > 1 else 99

d = sys.argv[1]
t = bfile(d, '225426'); tr = [t[i:i + 3] for i in range(0, len(t) - 2, 3)]
assert all(a + b == c for a, b, c in tr)
a1, c1 = bfile(d, '130511'), bfile(d, '130510')
tr += [[a, c - a, c] for a, c in zip(a1, c1)]
print(f'abc-hits: {len(tr)} triples, max c = {max(c for *_, c in tr)}')
for r in (3, 4):
    hits = {tuple(x) for x in tr if all(minexp(v) >= r for v in x)}
    print(f'  all terms {r}-powerful (1 allowed): {sorted(hits)}')
s, b, c = bfile(d, '376149'), bfile(d, '376144'), bfile(d, '376143')
qs = [(x, y, z, x + y + z) for x, y, z in zip(s, b, c)]
print(f'abcd quadruples (a=+-1): {len(qs)}, max d = {max(q[3] for q in qs)}')
for r in (3, 4, 5):
    hits = [q for q in qs if all(minexp(abs(v)) >= r for v in q)]
    print(f'  all |terms| {r}-powerful: {hits}')
