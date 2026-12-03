"""Random-model check for case E (bad term = the sum e): per octave, expected = |Q in octave| * (#triples a<=b<=c with sum in octave)/(octave length),
vs observed E-case near-misses (all, before the coprimality filter is not available -> we compare with coprime ones; the ratio should be ~constant
across octaves if no structure). Uses P.txt/Q.txt of the current X."""
import sys, re, numpy as np
from math import log2
X = int(float(sys.argv[1]))
P = np.array([int(l) for l in open('P.txt')], dtype=np.uint64)
Q = np.array([int(l.split()[0]) for l in open('Q.txt')], dtype=np.float64)
n = len(P)
S = np.sort(np.concatenate([P[i] + P[i:][P[i] + P[i:] <= X] for i in range(n)]))  # pair sums a<=b (unordered)
obs = {}
seen = set()
for line in open(sys.argv[2]):
    if not line.startswith('E') or 'k=1 ' in line: continue
    v = [int(x) for x in re.findall(r'\d+', line.split(None, 2)[2])]
    if len(set(v[:3])) < 3: continue
    key = tuple(sorted(v[:3]))
    if key in seen: continue
    seen.add(key); b = int(log2(v[3])); obs[b] = obs.get(b, 0) + 1
print('oct  Qcount  triples-in-oct  expected(ordered/6)  observed_coprime  ratio')
for b in range(10, int(log2(X))):
    lo, hi = 2**b, 2**(b + 1)
    # ordered-ish count: pairs(unordered) x c, divide by 3 for unordered triple
    t = sum(int(np.searchsorted(S, hi - int(c), 'left') - np.searchsorted(S, max(lo - int(c), 0), 'left')) for c in P if c < hi) / 3
    qn = int(((Q >= lo) & (Q < hi)).sum())
    ex = qn * t / (hi - lo); o = obs.get(b, 0)
    print(f'{b:3d} {qn:7d} {t:14.0f} {ex:12.3f} {o:6d} {o/ex if ex else 0:8.3f}')
