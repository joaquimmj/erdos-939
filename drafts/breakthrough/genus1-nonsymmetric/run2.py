"""Driver: for every pattern and chart, eliminate everything but b over Q with msolve (multimodular, -e), factor the
b-polynomial with Sage.  Restart-safe (appends to out_run2.txt, skips done keys).  usage: run2.py H PATTERNS..."""
import sys, os, subprocess, itertools, time
from sage.all import QQ, PolynomialRing
H = int(sys.argv[1]); pats = sys.argv[2:]
from gen import system, system_h
OUT = f'out_run2_h{H}' + os.environ.get('TAG', '') + '.txt'
done = set(l.split()[0] + ' ' + l.split()[1] for l in open(OUT)) if os.path.exists(OUT) else set()
Rb = PolynomialRing(QQ, 'b')
ncharts = 2 if H == 2 else 3
for pat in pats:
    for chart in itertools.product([str(i) for i in range(ncharts)], repeat=4):
        chart = ''.join(chart)
        if f'{pat} {chart}' in done: continue
        r = system_h(pat, chart, H) if os.environ.get("NEWH") == "1" else system(pat, chart, H)
        if r is None: res = 'skip'
        else:
            names, eqs = r
            fn = f'ms/h{H}_{pat}_{chart}.ms'
            with open(fn, 'w') as f:
                f.write(','.join(names) + '\n0\n' + ',\n'.join(str(e).replace(' ', '') for e in eqs) + '\n')
            t = time.time()
            try:
                subprocess.run(f'ulimit -v 3000000; nice -n 10 msolve -e {len(names)-1} -g 2 -f {fn} -o {fn}.out',
                               shell=True, timeout=1500, check=True, capture_output=True)
                txt = open(fn + '.out').read().split('#---')[-1].strip().strip(':').strip()
                polys = [s.strip() for s in txt.strip('[]').split(',') if s.strip()]
                if polys == ['1']: res = 'EMPTY'
                elif polys == ['0'] or polys == []: res = 'B-FREE ' + txt[:100]
                else:
                    res = 'FACTORS ' + str([(str(f), e) for p in polys for f, e in Rb(p).factor()])
            except subprocess.TimeoutExpired: res = 'TIMEOUT'
            except Exception as e: res = 'ERR ' + str(e)[:200]
            res += ' (%.0fs)' % (time.time() - t)
            os.remove(fn)
        with open(OUT, 'a') as f: f.write(f'{pat} {chart} {res}\n')
        print(pat, chart, res, flush=True)
