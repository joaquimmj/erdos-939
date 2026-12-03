"""Soundness of the quotient exclusions (L, R, D) of fermat4.py, which claim F: A x^4 + B y^4 = C z^4 has NO rational point
with xyz != 0: list all primitive points with x, y <= 40 on curves with A <= B, C <= 100 (fourth-power-free, pairwise
coprime), and check that fermat4's quotient tests (local4 skipped) never exclude such a curve."""
import sys; sys.path.insert(0, '.')
from fermat4 import ff4, check_quotient, is_rat_power
from math import gcd
F = [n for n in range(1, 101) if ff4(n)[1] == 1]
pointed = set()
for A in F:
    for B in F:
        if B < A or gcd(A, B) > 1: continue
        for x in range(1, 41):
            for y in range(1, 41):
                if gcd(x, y) > 1: continue
                s = A * x**4 + B * y**4
                C = ff4(s)[0]   # s = C z^4 with C fourth-power-free is unique
                if C <= 100 and gcd(C, A * B) == 1: pointed.add((A, B, C))
print(len(pointed), 'pointed curves found')
bad = 0
for A, B, C in sorted(pointed):
    L1 = lambda u: 'p' if is_rat_power((A * u**4 + B) / C, 4) else None
    L2 = lambda u: 'p' if is_rat_power((C * u**4 - A) / B, 4) else None
    L3 = lambda u: 'p' if is_rat_power((C * u**4 - B) / A, 4) else None
    res = [check_quotient(a, b, c, L) for a, b, c, L in ((A, B, C, L1), (C, -A, B, L2), (C, -B, A, L3))]
    if any(r in ('L', 'R', 'D') for r in res): bad += 1; print('UNSOUND', A, B, C, res)
print('unsound exclusions:', bad)
