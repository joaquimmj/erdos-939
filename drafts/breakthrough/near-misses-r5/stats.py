"""Octave statistics of coprime near-misses (from raw hits): counts per (log2 e) bucket and per k, all k<=K vs small k.
Heuristic (random model): near-misses with cofactor k and sum ~x: density ~ k^(-1/5) x^(-6/5) dx, i.e. per octave ~ k^(-1/5) x^(-1/5)."""
import re, sys
from math import log2
from collections import Counter
seen = {}
for line in open(sys.argv[1]):
    k = int(re.search(r'k=(\d+)', line).group(1))
    v = [int(x) for x in re.findall(r'\d+', line.split(None, 2)[2])]
    if len(set(v[:3])) < 3 or 1 in v: continue
    seen[(tuple(sorted(v[:3])), v[3])] = k
oc = Counter(); ock = Counter(); kk = Counter()
for (l, e), k in seen.items():
    b = int(log2(e)); oc[b] += 1; kk[k] += 1
    if k <= 30: ock[b] += 1
print('distinct coprime near-misses', len(seen))
print('octave  all(k<=K)  k<=30   expected-shape 2^(-b/5) scaled')
b0 = 30
for b in sorted(oc):
    print(f'{b:3d} {oc[b]:6d} {ock[b]:6d}   {oc[b0]*2**(-(b-b0)/5):7.1f}')
print('k counts (k<=60):', sorted((k, c) for k, c in kk.items() if k <= 60))
