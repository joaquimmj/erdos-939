"""Tests for r4check.c (run from this folder after `gcc -O2 -o r4check r4check.c`).
1) k = 4, B = 1e9: number of unordered pairs a <= b <= B of 4-full numbers with a+b 4-full, by brute force with Python sets,
   equals r4check's sums4full over all summand indices; 0 coprime hits.
2) k = 3 list (r4check only reads the list file), B = 1e10: the merge must find Nitaj's r = 3 triple(s)
   (exercises the HIT path), and agree with brute force on all counts."""
import subprocess, os, sys, re
from math import gcd
from bisect import bisect_right

def kfull(k, X):
    from sympy import primerange
    ps = list(primerange(2, int(X ** (1 / k)) + 2))
    out = []
    def rec(v, i):
        out.append(v)
        for j in range(i, len(ps)):
            p = ps[j]; q = p ** k
            if v * q > X: break
            w = v * q
            while w <= X:
                rec(w, j + 1); w *= p
    rec(1, 0); return sorted(out)

def write(vals, fn):
    with open(fn, 'wb') as f:
        for v in vals: f.write(v.to_bytes(16, 'little'))

def brute(vals, B):
    S = set(vals); summ = vals[:bisect_right(vals, B)]
    tot = hits = 0; H = []
    for i, a in enumerate(summ):
        for b in summ[i:]:
            if a + b in S:
                tot += 1
                if gcd(a, b) == 1: hits += 1; H.append((a, b, a + b))
    return tot, hits, H

tmp = os.environ.get('TMPDIR', '/tmp')
for k, B in ((4, 10**9), (3, 10**10)):
    vals = kfull(k, 2 * B); fn = os.path.join(tmp, f'test_k{k}.bin'); write(vals, fn)
    ns = bisect_right(vals, B)
    out = subprocess.run(['./r4check', 'run', str(B), fn, '0', str(ns)], capture_output=True, text=True, check=True).stdout
    m = re.search(r'sums4full=(\d+) .*coprime_hits=(\d+)', out)
    tot, hits, H = brute(vals, B)
    print(f'k={k} B={B}: r4check sums={m.group(1)} hits={m.group(2)} | brute sums={tot} hits={hits} {H}')
    assert (int(m.group(1)), int(m.group(2))) == (tot, hits)
    if k == 3: assert hits >= 1
print('all tests passed')
