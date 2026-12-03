"""Fraction of the enumerated systems (repo enumeration rule of identities_general.py, before symmetry reduction)
that survive the sharp Pluecker test and the Riemann-Hurwitz test.  usage: prune_stats.py K maxstructures"""
import sys, itertools, time; sys.path.insert(0, '.')
src = open('/home/user/erdos-939/search/identities_general.py').read()
ns = {}; exec(src.split('if not COUNT:')[0].split('import sys, itertools, time')[1].replace('R_, K, part, nparts = (int(a) for a in sys.argv[1:5]); COUNT = len(sys.argv) > 5', ''), {'R_': 5, 'itertools': itertools, 'K': 0}, ns)
from plucker import excess; from rh import rh_slack
K = int(sys.argv[1]); maxs = int(sys.argv[2]); R_ = 5
ns['exps'].__globals__['R_'] = 5
tot = [0, 0, 0]; t0 = time.time()
for nst, st in enumerate(ns['structures'](K)):
    if nst >= maxs or time.time() - t0 > 1200: break
    c = [0, 0, 0]
    for d in range(max(5*len(t) for t in st), 2*K + 6 + 1):
        for pat in itertools.product(*[list(ns['exps'](len(t), d)) for t in st]):
            A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
            if min(A) or min(B) or d > 2*K - 6 + sum(min(a, 2) for a in A) + sum(min(b, 2) for b in B): continue
            if any(st[i] == st[j] and pat[i] <= pat[j] for i in range(4) for j in range(i)) : continue
            c[0] += 1; e = excess(st, pat, d)
            if e is None or e < 0: continue
            c[1] += 1
            if rh_slack(st, pat, d) >= 0: c[2] += 1
    print(st, c, flush=True); tot = [x + y for x, y in zip(tot, c)]
print('TOTAL repo-bound / pluecker / pluecker+RH:', tot, f'{time.time()-t0:.0f}s')
