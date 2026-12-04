import sys, time, ast
sys.argv = ['decide.py', 'x', '/dev/null', '0', '1', '1']
exec(open('decide.py').read().split("out = open(outf, 'a')")[0])
from sage.all import GF
l = open(sys.argv[1] if len(sys.argv) > 6 else 'one.txt').readline()
name, st, pat, d, ex, K, L = l.strip().split('|')[:7]
st, pat, d, L = ast.literal_eval(st), ast.literal_eval(pat), int(d), int(L)
I = build(PR[0], st, pat, L); gens = list(I.gens()); P = I.ring()
eqs, sat = gens[:-1], gens[-1]
print('vars', P.ngens(), 'eqs', len(eqs), 'degs', [e.total_degree() for e in eqs])
for m in (2, 3, 4, 5, 6):
    sub = sorted(eqs, key=lambda e: e.total_degree())[:P.ngens() - 1 + m] + [sat]
    t0 = time.time(); r = is_one(P.ideal(sub)); print('lowest-degree subset', len(sub) - 1, r, round(time.time() - t0, 1), flush=True)
    if r: break
