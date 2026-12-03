"""Dedupe hits, factor, score = log(e)/log(k) (e = largest term = the sum). Sorted best first."""
import re, sys
from math import log
from sympy import factorint
fs = lambda n: '*'.join(f'{p}^{e}' if e > 1 else str(p) for p, e in sorted(factorint(n).items()))
seen = {}
for line in open(sys.argv[1]):
    k = int(re.search(r'k=(\d+)', line).group(1))
    nums = re.findall(r'(\d+)(\*?)', line.split(None, 2)[2])
    vals = [(int(x), s == '*') for x, s in nums]
    lhs, (e, estar) = vals[:3], vals[3]
    key = (tuple(sorted(x for x, _ in lhs)), e)
    bad = 'e' if estar else [i for i, (x, s) in enumerate(sorted(lhs)) if s][0]
    seen[key] = (k, bad)
rows = []
for (lhs, e), (k, bad) in seen.items():
    rows.append((log(e) / log(k) if k > 1 else 999.0, k, lhs, e, bad))
rows.sort(reverse=True)
for sc, k, lhs, e, bad in rows[:int(sys.argv[2]) if len(sys.argv) > 2 else None]:
    dup = ' DUP' if len(set(lhs)) < 3 else ''
    print(f'{sc:6.2f} k={k:<4} bad={bad} | ' + ' + '.join(fs(x) for x in lhs) + ' = ' + fs(e) + dup)
