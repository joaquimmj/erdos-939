"""usage: drive.py p configs.txt [part nparts]  -> feeds general configs (ex, st, d, pat) to ./modp, prints its output
first dimG labels fixed to 1, -1, 2 (dimG = 1 + [all a = 0] + [all b = 0], as in genenum.py / nsolve.setup_general)"""
import sys, ast, subprocess
p = int(sys.argv[1]); part, npart = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
import os
DONE = set()   # resume: env OUT = output file, configs already DONE there are skipped
if os.environ.get('OUT') and os.path.exists(os.environ['OUT']):
    DONE = {int(l.split()[1]) for l in open(os.environ['OUT']) if l.startswith('DONE ')}
lines = []
for k, l in enumerate(open(sys.argv[2])):
    if k % npart != part or k in DONE: continue
    ex, st, d, pat = ast.literal_eval(l)
    L = 1 + max(x for t in st for x in t)
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    dimG = 1 + (max(A) == 0) + (max(B) == 0)
    spec = [k, d, L, dimG] + [1, -1, 2][:dimG]
    for i in range(4):
        spec += [pat[i][0], len(st[i])]
        for x, e in zip(st[i], pat[i][1]): spec += [x, e]
    lines.append(' '.join(map(str, spec)))
sys.stdout.flush()   # output streamed (a timeout keeps the configs already DONE)
subprocess.run(['./modp3', str(p)], input='\n'.join(lines) + '\n', text=True, cwd=sys.path[0], stdout=sys.stdout)
