# The 8126 MODHARD systems excluded mod p by search/decide_modhard.py (MH ONE) or search/decide_sp.py (SP ONE),
# with (d, pattern) from the matching K6_part file (loc numbers are per part). Writes ones.txt: 'part loc d st | pat src'.
import re
out = open('ones.txt', 'w'); n = 0; seen = set()
for p in range(4):
    pats = {}
    for l in open(f'/home/user/k6out/K6_part{p}.txt'):
        m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (.*)', l.strip())
        if m: pats[(m[1], m[2])] = (m[3], m[4])
    for src in ('MH', 'SP'):
        for l in open(f'/home/user/k6out/{src}_part{p}.txt'):
            m = re.match(r'ONE (\(.*\)\)) (\d+)', l.strip())
            if m and (p, m[1], m[2]) not in seen:
                seen.add((p, m[1], m[2])); d, pat = pats[(m[1], m[2])]; out.write(f'{p} {m[2]} {d} {m[1]} | {pat} | {src}\n'); n += 1
print(n)
