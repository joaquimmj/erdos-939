"""classify SURVIVOR lines of negsym.py: PULLBACK = every term fixed by t -> -t (sigma = id), i.e. an identity in u = t^2
pulled back (K/2 incidences in u, already classified for K/2 <= 5); IDENTICAL = two equal terms (trivial); otherwise NEW (printed in full)."""
import sys, ast, collections
c = collections.Counter()
for f in sys.argv[1:]:
    for l in open(f):
        if not l.startswith('SURVIVOR'): continue
        key = ast.literal_eval(l.split(' dim=')[0][9:])
        st, sig, pi, d, pat, eps = key
        if any(st[i] == st[j] and pat[i] == pat[j] for i in range(4) for j in range(i)): c['IDENTICAL'] += 1
        elif all(a == b for a, b in sig): c['PULLBACK'] += 1
        else: c['NEW'] += 1; print(l.strip()[:600])
print(dict(c))
