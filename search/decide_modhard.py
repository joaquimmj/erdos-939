# Decide MODHARD systems mod p without the 0.5 s / 2 s limits: usage decide_modhard.py in.txt out.txt
# out gets 'ONE st loc' (excluded mod p), 'TIMEOUT st loc' (> 300 s) or 'NOTONE st loc d pat' (survives: check!).
# Restart-safe: skips systems already in out; a wrapper logs the one in out.cur if the process is killed.
import sys, re, ast
src, out = sys.argv[1], sys.argv[2]
sys.argv = ['x', '5', '6', '0', '1']
exec(open(__file__.replace('decide_modhard.py', 'identities_general.py')).read().split('import os, ast')[0])
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
import os
done = set()
if os.path.exists(out):
    for l in open(out): done.add(' '.join(l.split(' ', 1)[1].split(')) ')[0:1]) + ')) ' + l.split(')) ', 1)[1].split()[0])
for l in open(src):
    m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (.*)', l.strip())
    if not m: continue
    key = f'{m[1]} {m[2]}'
    if key in done: continue
    st, d, pat = ast.literal_eval(m[1]), int(m[3]), ast.literal_eval(m[4]); L = 1 + max(x for t in st for x in t)
    with open(out + '.cur', 'w') as fc: fc.write(key)
    try:
        alarm(300); one = is_one(F1.minors(st, pat, L)) or is_one(F1.ideal(st, pat, L)); cancel_alarm()
        r = 'ONE' if one else 'NOTONE'
    except AlarmInterrupt: r = 'TIMEOUT'
    with open(out, 'a') as fo: fo.write(f'{r} {key}' + (f' {d} {pat}' if r == 'NOTONE' else '') + '\n')
    done.add(key)
open(out + '.cur', 'w').close()
print('FINISHED', flush=True)
