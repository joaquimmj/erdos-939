"""Driver for setup_m.system_m: all class patterns (up to translation and group automorphisms) and all 16 charts;
msolve over Q eliminating everything but t.  Restart-safe.  usage: run_m.py FAMILY m"""
import sys, os, subprocess, itertools, time
from sage.all import QQ, PolynomialRing
from setup_m import system_m, family
name, m = sys.argv[1], int(sys.argv[2])
a, E, G = family(name); n = len(G)
# group law on indices
add = [[G.index(G[i] + G[j]) for j in range(n)] for i in range(n)]
neg = [G.index(-G[i]) for i in range(n)]
def autos():
    # all bijections of indices preserving the group law and fixing 0
    res = []
    for perm in itertools.permutations(range(1, n)):
        f = [0] + list(perm)
        if all(f[add[i][j]] == add[f[i]][f[j]] for i in range(n) for j in range(n)): res.append(f)
    return res
AUT = autos()
def canon(ms):
    best = None
    for f in AUT:
        for c in range(n):
            key = tuple(sorted(add[f[g]][c] for g in ms))
            if best is None or key < best: best = key
    return best
pats = sorted({canon(ms) for ms in itertools.combinations_with_replacement(range(n), 4) if len(set(ms)) > 1})
print(name, 'm =', m, 'patterns:', pats, flush=True)
OUT = f'out_m_{name}_{m}.txt'
done = set(' '.join(l.split()[:2]) for l in open(OUT)) if os.path.exists(OUT) else set()
Rt = PolynomialRing(QQ, 't')
for pat in pats:
    ps = ''.join(map(str, pat))
    for chart in itertools.product('01', repeat=4):
        chart = ''.join(chart)
        if f'{ps} {chart}' in done: continue
        r = system_m(name, m, pat, chart); t0 = time.time()
        if r is None: res = 'skip'
        else:
            names, eqs = r; fn = f'ms/m_{name}_{m}_{ps}_{chart}.ms'
            open(fn, 'w').write(','.join(names) + '\n0\n' + ',\n'.join(str(e).replace(' ', '') for e in eqs) + '\n')
            try:
                pr = subprocess.run(f'ulimit -v 3000000; nice -n 10 msolve -e {len(names)-1} -g 2 -f {fn} -o {fn}.out',
                                    shell=True, timeout=1500, capture_output=True)
                if pr.returncode != 0: res = f'ERR rc={pr.returncode} (positive-dimensional? rerun with bpoly)'
                else:
                    txt = open(fn + '.out').read().split('#---')[-1].strip().strip(':').strip()
                    polys = [s.strip() for s in txt.strip('[]').split(',') if s.strip()]
                    if polys == ['1']: res = 'EMPTY'
                    elif polys in (['0'], []): res = 'T-FREE'
                    else: res = 'FACTORS ' + str([(str(f), e) for p in polys for f, e in Rt(p.replace('t', 't')).factor()])
            except subprocess.TimeoutExpired: res = 'TIMEOUT'
            for f in (fn, fn + '.out'):
                if os.path.exists(f): os.remove(f)
        line = f'{ps} {chart} {res} ({time.time()-t0:.0f}s)'
        open(OUT, 'a').write(line + '\n'); print(line, flush=True)
