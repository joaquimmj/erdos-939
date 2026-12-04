"""Apply the refined Pluecker filter (plucker2.py) to the 951 K=6 systems left TIMEOUT by the repo's decide_sp pass
(results/kgen/SP_part*.txt, systems listed as MODHARD in results/kgen/K6_part*.txt)."""
import ast, sys
sys.path.insert(0, '.')
from plucker2 import ok, wmin
R = '/home/user/erdos-939/results/kgen/'
tot = kill = 0; keep = []
for p in range(4):
    mh = {}
    for l in open(R + f'K6_part{p}.txt'):
        if l.startswith('MODHARD'):
            try:   # a few lines are interleaved with PROGRESS output: skip them (reported below if needed)
                s = l[8:]; i = s.index(')) ') + 2
                st = ast.literal_eval(s[:i]); rest = s[i:].split(None, 2)
                mh[(st, int(rest[0]))] = (int(rest[1]), ast.literal_eval(rest[2]))
            except Exception: pass
    for l in open(R + f'SP_part{p}.txt'):
        if not l.startswith('TIMEOUT'): continue
        s = l[8:]; i = s.rindex(' ')
        st, loc = ast.literal_eval(s[:i]), int(s[i:])
        if (st, loc) not in mh: print('MISSING', st, loc); continue
        d, pat = mh[(st, loc)]
        tot += 1
        if ok(st, pat, d): keep.append((p, st, loc, d, pat))
        else: kill += 1
print('TIMEOUT systems', tot, 'killed by refined Pluecker', kill, 'left', len(keep))
with open('k6_timeouts_left.txt', 'w') as f:
    for k in keep: f.write(repr(k) + '\n')
