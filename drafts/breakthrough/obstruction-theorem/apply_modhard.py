"""Apply the Pluecker test to all K=6 MODHARD systems; report which are excluded, by status (ONE/TIMEOUT/STUCK/SP)."""
import re, ast, glob, collections, sys
sys.path.insert(0, '.')
from plucker import excess
R = '/home/user/erdos-939/results/kgen/'
pats = {}
for f in glob.glob(R + 'K6_part*.txt'):
    for l in open(f):
        if l.startswith('MODHARD '):
            m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (\(.*\))\s*$', l)
            if not m: print('skip', l[:80]); continue
            try: pats[(ast.literal_eval(m[1]), int(m[2]))] = (int(m[3]), ast.literal_eval(m[4]))
            except Exception: print('skip', l[:80])
status = {}
for f in sorted(glob.glob(R + 'MH_part*.txt')) + sorted(glob.glob(R + 'SP_part*.txt')):
    tag = 'SP' if 'SP_' in f else 'MH'
    for l in open(f):
        s, rest = l.split(' ', 1); i = rest.rindex(' '); key = (ast.literal_eval(rest[:i]), int(rest[i+1:]))
        if tag == 'SP' and s == 'ONE': status[key] = 'SP_ONE'
        elif tag == 'MH': status.setdefault(key, s)
cnt = collections.Counter(); exs = collections.Counter(); undecided_left = []
for key, (d, pat) in pats.items():
    e = excess(key[0], pat, d); s = status.get(key, 'NOSTATUS'); bad = e is None or e < 0
    cnt[(s, bad)] += 1
    if not bad and s not in ('ONE', 'SP_ONE'): undecided_left.append((key, d, pat, e))
    if s not in ('ONE','SP_ONE'): exs[e] += 1
print('total MODHARD', len(pats))
for k in sorted(cnt): print(k, cnt[k])
print('excess histogram on undecided:', sorted(exs.items(), key=lambda x: (x[0] is None, x[0] if x[0] is not None else 0)))
print('undecided and NOT excluded by Pluecker:', len(undecided_left))
for x in undecided_left[:10]: print(x)
from rh import rh_slack
left2 = [x for x in undecided_left if rh_slack(x[0][0], x[2], x[1]) >= 0]
print('after RH test also:', len(left2))
import collections
print(collections.Counter(x[0][0] for x in left2))
with open('remaining_after_tests.txt', 'w') as f:
    for x in left2: f.write(f'{x[0][0]} {x[0][1]} {x[1]} {x[2]} plucker_excess={x[3]}\n')
# soundness cross-check: systems decided ONE are irrelevant; we only check no contradiction is possible.
