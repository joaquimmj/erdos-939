import re, ast, glob, collections, sys
sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/obstruction-theorem')
from plucker import excess
from rh import rh_slack
R = '/home/user/erdos-939/results/kgen/'
pats = {}
for f in sorted(glob.glob(R + 'K6_part*.txt')):
    part = f[-5]
    for l in open(f):
        if l.startswith('MODHARD '):
            m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (\(.*\))\s*$', l)
            if not m: continue
            pats[(part, ast.literal_eval(m[1]), int(m[2]))] = (int(m[3]), ast.literal_eval(m[4]))
final = {}
for f in sorted(glob.glob(R + 'SP_part*.txt')):
    part = f[-5]
    for l in open(f):
        s, rest = l.split(' ', 1)
        m = re.match(r'(\(.*?\)\)) (\d+)', rest)
        final[(part, ast.literal_eval(m[1]), int(m[2]))] = s
print('final statuses', collections.Counter(final.values()))
c = collections.Counter(); left = []
for key, s in final.items():
    if s != 'TIMEOUT': continue
    d, pat = pats[key]
    e = excess(key[1], pat, d); bad = e is None or e < 0
    c[bad] += 1
    if not bad: left.append((key, d, pat, e, rh_slack(key[1], pat, d)))
print('TIMEOUT excluded by Thm B:', c[True], 'not excluded:', c[False])
print('structures left', collections.Counter(str(x[0][1]) for x in left))
print('d left', collections.Counter(x[1] for x in left))
print('RH-excluded among left', sum(1 for x in left if x[4] < 0))
# sanity: NOTONE systems must pass Thm B
for key, s in final.items():
    if s == 'NOTONE':
        d, pat = pats[key]; print('NOTONE', key, d, pat, 'excess', excess(key[1], pat, d))
