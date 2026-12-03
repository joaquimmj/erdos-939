"""Classify COLL=1 hits: DISTINCT (roots pairwise distinct, nonzero), COMMON (after merging, the four terms share a root:
0 or a value in F_p -> reduction of a lower-degree relation, degenerate), else MERGED (genuine collision hit).
usage: classify_coll.py configs.txt hits.txt"""
import sys, ast, collections
cfg = [ast.literal_eval(l) for l in open(sys.argv[1])]
cnt = collections.Counter(); ex = {}
for l in open(sys.argv[2]):
    if not l.startswith('HIT'): continue
    w = l.split(); k = int(w[1]); i0 = w.index('roots'); i1 = w.index('lam')
    val = list(map(int, w[i0 + 1:i1]))
    _, st, d, pat = cfg[k]
    if len(set(val)) == len(val) and 0 not in val: kind = 'DISTINCT'
    else:
        sets = []
        for i in range(4):
            s = {val[x] for x in st[i]}
            if pat[i][0] > 0: s.add(0)
            sets.append(s)
        kind = 'COMMON' if set.intersection(*sets) else 'MERGED'
    cnt[(k, kind)] += 1; ex.setdefault((k, kind), l.strip())
for (k, kind), n in sorted(cnt.items()):
    if kind != 'COMMON': print(kind, k, n, cfg[k], '|', ex[(k, kind)])
print('totals', collections.Counter(kind for (k, kind) in cnt.elements()))
