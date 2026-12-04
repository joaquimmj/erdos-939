# Collect the 951 K=6 systems left TIMEOUT by search/decide_sp.py, with their (d, pattern) from the matching K6_part file.
# loc numbers are per part: SP_part p <-> K6_part p (see the bug note in notes/o3_identities.md).
import re, sys
out = open('timeouts.txt', 'w'); n = 0
for p in range(4):
    pats = {}
    for l in open(f'/home/user/k6out/K6_part{p}.txt'):
        m = re.match(r'MODHARD (\(.*?\)\)) (\d+) (\d+) (.*)', l.strip())
        if m: pats[(m[1], m[2])] = (m[3], m[4])
    for l in open(f'/home/user/k6out/SP_part{p}.txt'):
        m = re.match(r'TIMEOUT (\(.*\)\)) (\d+)', l.strip())
        if m: d, pat = pats[(m[1], m[2])]; out.write(f'{p} {m[2]} {d} {m[1]} | {pat}\n'); n += 1
print(n)
