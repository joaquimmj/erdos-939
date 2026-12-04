"""Canonical form of a system under term permutations, root relabelling and t -> 1/t (a <-> b). usage: dedupe.py in out"""
import sys, ast, itertools
def key(st, pat, d):
    best = None
    for inv in (0, 1):
        P = [(d - a - sum(es), es) if inv else (a, es) for a, es in pat]
        for order in itertools.permutations(range(4)):
            m = {}; terms = []
            for o in order:
                for x in st[o]: m.setdefault(x, len(m))
            for o in order:
                terms.append((P[o][0], tuple(sorted((m[x], e) for x, e in zip(st[o], P[o][1])))))
            k = tuple(terms)
            if best is None or k < best: best = k
    return best
seen = set(); n = 0; out = open(sys.argv[2], 'w')
for l in open(sys.argv[1]):
    f = l.strip().split('|'); st, pat, d = ast.literal_eval(f[1]), ast.literal_eval(f[2]), int(f[3])
    k = key(st, pat, d); n += 1
    if k in seen: continue
    seen.add(k); out.write(l)
print(n, len(seen))
