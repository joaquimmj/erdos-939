# Exact-over-Q decision of K=6 systems (sample), to estimate the cost of turning the mod-p verdicts into proofs.
# usage: exactq.py listfile out.txt engine  (engine: sing = Singular slimgb over QQ, sp form; msq = msolve over QQ)
# env XT = time limit (s). Restart-safe. ONE = Groebner basis over Q is {1} (Singular: exact; msolve over Q: see NOTES).
import sys, subprocess, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build import *
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
TL = int(os.environ.get('XT', 300)); src, out, eng = sys.argv[1:4]
done = set(' '.join(l.split()[1:3]) for l in open(out)) if os.path.exists(out) else set()
tmp = f'/tmp/claude-0/msq_{os.getpid()}.ms'
for line in open(src):
    p, loc, d, st, pat = parse(line)
    if f'{p} {loc}' in done: continue
    R, eqs, sat, g = system(st, pat, QQ, sp=True); t0 = time.time()
    if eng == 'sing':
        try:
            alarm(TL); G = R.ideal(eqs + [1 - g['w']*sat]).groebner_basis('libsingular:slimgb'); cancel_alarm()
            r = 'ONE' if any(x.is_constant() and x != 0 for x in G) else 'NOTONE'
        except AlarmInterrupt: r = 'TIMEOUT'
    else:
        open(tmp, 'w').write(msolve_input(R, eqs, sat, g, 0))
        try:
            o = subprocess.run(['msolve', '-f', tmp], capture_output=True, text=True, timeout=TL).stdout.strip()
            r = 'ONE' if o == '[-1]:' else 'NOTONE'
        except subprocess.TimeoutExpired: r = 'TIMEOUT'
    with open(out, 'a') as fo: fo.write(f'{r} {p} {loc} {d} {time.time()-t0:.1f}s {eng}\n')
print('FINISHED', flush=True)
