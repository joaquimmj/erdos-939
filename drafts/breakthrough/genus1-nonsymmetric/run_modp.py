"""Screen every (pattern, chart) mod p with msolve; for 0-dimensional systems also the factor degrees of the
characteristic polynomial of b (a rational b would give a linear factor).  Restart-safe.
usage: run_modp.py H p PATTERNS...   (env GOLD, EXTRA, SATR as in gen.py; TAG names the output file)"""
import sys, os, itertools, time
H, p = int(sys.argv[1]), int(sys.argv[2]); pats = sys.argv[3:]
from bpoly_modp import charpoly_b
OUT = f'out_modp_h{H}_{p}' + os.environ.get('TAG', '') + '.txt'
done = set(' '.join(l.split()[:2]) for l in open(OUT)) if os.path.exists(OUT) else set()
for pat in pats:
    for chart in itertools.product([str(i) for i in range(H)], repeat=4):
        chart = ''.join(chart)
        if f'{pat} {chart}' in done: continue
        t = time.time()
        try:
            cp = charpoly_b(pat, chart, H, p)
            if cp is None: res = 'skip'
            elif isinstance(cp, str): res = cp
            else:
                fd = sorted((f.degree(), e) for f, e in cp.factor())
                res = f'DEG {cp.degree()} factors {fd}' + (' LINEAR ' + str([(-f[0]) for f, e in cp.factor() if f.degree() == 1]) if any(d == 1 for d, e in fd) else '')
        except Exception as e: res = 'ERR ' + str(e)[:150]
        line = f'{pat} {chart} {res} ({time.time()-t:.0f}s)'
        open(OUT, 'a').write(line + '\n'); print(line, flush=True)
