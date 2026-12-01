# Decide one K=5 system exactly over Q with no time limit: usage decide_one.py 'st' 'pat' (minors first, then full ideal).
import sys, ast
st, pat = ast.literal_eval(sys.argv[1]), ast.literal_eval(sys.argv[2])
sys.argv = ['x', '5', '5', '0', '1']
exec(open(__file__.replace('decide_one.py', 'identities_general.py')).read().split('import os, ast')[0])
L = 1 + max((x for t in st for x in t), default=0)
if is_one(FQ.minors(st, pat, L)): print('MINORS', flush=True)
elif is_one(FQ.ideal(st, pat, L)): print('EXCLUDED', flush=True)
else: print('SURVIVOR', flush=True)
