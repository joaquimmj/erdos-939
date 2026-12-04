import sys, subprocess, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build import *
P = int(os.environ.get('PR', 536870909)); k = GF(P)
lines = open('timeouts.txt').read().splitlines()
for i in map(int, sys.argv[1:]):
    p, loc, d, st, pat = parse(lines[i])
    for sp in (True, False):
        R, eqs, sat, g = system(st, pat, k, sp=sp)
        fn = f'/tmp/claude-0/ms_{i}_{int(sp)}.ms'; open(fn, 'w').write(msolve_input(R, eqs, sat, g, P))
        t0 = time.time()
        try: out = subprocess.run(['msolve', '-g', '1', '-f', fn], capture_output=True, text=True, timeout=600).stdout
        except subprocess.TimeoutExpired: out = 'TIMEOUT'
        print(i, d, 'sp' if sp else 'full', f'{time.time()-t0:.1f}s', out.strip()[:80].replace('\n',' '), flush=True)
