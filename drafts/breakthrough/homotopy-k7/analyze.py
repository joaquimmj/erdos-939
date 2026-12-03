"""list SOL configurations of run.py outputs, flag 'conic' type (d = 10, all exponents a, b, e multiples of 5: then the
identity is sum lambda_i Q_i^5 = 0 with binary quadratic forms Q_i, i.e. a placement of the Fermat-quintic conic)"""
import sys, ast
for f in sys.argv[1:]:
    for l in open(f):
        if not l.startswith('SOL '): continue
        cfg = ast.literal_eval(l.split(' ', 2)[2].rsplit(' nsols', 1)[0])
        d, pat = (cfg[5], cfg[6]) if len(cfg) == 7 else (cfg[2], cfg[3])
        B = [d - a - sum(e) for a, e in pat]
        conic = d == 10 and all(a % 5 == 0 for a, _ in pat) and all(b % 5 == 0 for b in B) and all(x % 5 == 0 for _, e in pat for x in e)
        print('CONIC ' if conic else 'OTHER ', f, l.split(' nsols')[0][:170])
