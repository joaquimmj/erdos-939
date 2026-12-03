"""K = 6 MODHARD systems not yet excluded by decide_modhard (ONE), as configs (ex, st, d, pat) for run.py"""
import ast, re, sys
out = open(sys.argv[1], 'w'); n = 0; seen = set()
for k in range(4):
    one = set()
    try:
        for l in open(f'/home/user/k6out/MH_part{k}.txt'):
            if l.startswith('ONE '):
                st, loc = l[4:].rsplit(' ', 1); one.add((ast.literal_eval(st), int(loc)))
    except FileNotFoundError: pass
    for l in open(f'/home/user/k6out/K6_part{k}.txt'):
        if not l.startswith('MODHARD '): continue
        body = l.strip()[8:]; dep = 0
        for j, ch in enumerate(body):
            dep += (ch == '(') - (ch == ')')
            if dep == 0: break
        try:
            st = ast.literal_eval(body[:j+1]); loc_, d_, pat_ = body[j+2:].split(' ', 2)
            loc = int(loc_); d = int(d_); pat = ast.literal_eval(pat_)
        except Exception: print('malformed', l.strip()[:150]); continue
        if (st, loc) in one or (st, d, pat) in seen: continue
        seen.add((st, d, pat))
        L = 1 + max(x for t in st for x in t); A = [a for a, _ in pat]; B = [d - a - sum(e) for a, e in pat]
        ex = d - L - 2 + 1 + (max(A) == 0) + (max(B) == 0)
        out.write(repr((ex, st, d, pat)) + '\n'); n += 1
print(n)
