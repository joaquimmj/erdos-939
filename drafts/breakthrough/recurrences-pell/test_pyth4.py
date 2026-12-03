# brute force for pyth4.py: list all coprime opposite-parity m>n<=L with m-n, m+n, 2mn powerful (partials) and compare
import sys, subprocess, re
from math import gcd
from sympy import factorint
L = int(sys.argv[1])
isp = lambda x: all(e >= 2 for e in factorint(x).values())
brute = {(m, n) for m in range(2, L+1) for n in range(1, m) if (m+n) % 2 and gcd(m, n) == 1 and isp(m-n) and isp(m+n) and isp(2*m*n)}
out = subprocess.run([sys.executable, 'pyth4.py', str(L)], capture_output=True, text=True).stdout
got = {tuple(map(int, l.split()[1:3])) for l in out.splitlines() if l.startswith('partial')}
print(len(brute), len(got), sorted(brute)[:8]); assert brute == got
