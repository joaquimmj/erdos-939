# Decide systems with msolve (F4, Berthomieu-Eder-Safey El Din) modulo a prime < 2^31.
# usage: ms.py listfile out.txt [mode sp|full] ; env PR = prime, MST = timeout seconds. Restart-safe (skips keys in out).
# Verdicts: ONE (msolve prints [-1]: no solution over the algebraic closure of GF(p)), NOTONE (anything else), TIMEOUT.
import sys, subprocess, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build import *
P = int(os.environ.get('PR', 536870909)); k = GF(P); TL = int(os.environ.get('MST', 600))
src, out = sys.argv[1], sys.argv[2]; mode = sys.argv[3] if len(sys.argv) > 3 else 'sp'
done = set(' '.join(l.split()[1:3]) for l in open(out)) if os.path.exists(out) else set()
tmp = f'/tmp/claude-0/ms_{os.getpid()}.ms'
for line in open(src):
    p, loc, d, st, pat = parse(line)
    if f'{p} {loc}' in done: continue
    R, eqs, sat, g = system(st, pat, k, sp=(mode == 'sp'))
    open(tmp, 'w').write(msolve_input(R, eqs, sat, g, P)); t0 = time.time()
    try:
        o = subprocess.run(['msolve', '-f', tmp], capture_output=True, text=True, timeout=TL).stdout.strip()
        r = 'ONE' if o == '[-1]:' else 'NOTONE'
    except subprocess.TimeoutExpired: r = 'TIMEOUT'; o = ''
    with open(out, 'a') as fo: fo.write(f'{r} {p} {loc} {time.time()-t0:.1f}s' + (f' {line.strip()} || {o[:200]!r}' if r == 'NOTONE' else '') + '\n')
print('FINISHED', flush=True)
