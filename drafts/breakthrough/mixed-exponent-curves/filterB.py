"""Filter shape systems by Theorem B (obstruction-theorem/plucker.py excess >= 0). usage: filterB.py in out"""
import sys, ast
sys.path.insert(0, '/home/user/erdos-939/drafts/breakthrough/obstruction-theorem')
from plucker import excess
n = k = 0; out = open(sys.argv[2], 'w')
for l in open(sys.argv[1]):
    name, st, pat, d, ex, K, L = l.strip().split('|')
    n += 1; e = excess(ast.literal_eval(st), ast.literal_eval(pat), int(d))
    if e is not None and e >= 0: k += 1; out.write(l.strip() + '|' + str(e) + '\n')
print(n, k)
