"""Self-check: every point of A x^4 + B y^4 = D w^2 found by PARI ratpoints (naive height <= 300) must be found by the
Mordell-Weil coset enumeration of r4_quartic.triple, and 'empty' triples must have no ratpoints point."""
import math, r4_quartic as R
from r4_quartic import pari
n = bad = 0
for A in range(1, 13):
    for B in range(A, 13):
        for D in range(1, 13):
            if not (R.fpf(A) and R.fpf(B) and R.sqf(D)) or math.gcd(A, B) != 1 or math.gcd(D, A*B) != 1 or (A == B != 1): continue
            rec, _ = R.triple(A, B, D, 400.0)
            pts = pari.hyperellratpoints(pari(f'{D*A}*x^4+{D*B}'), 300)
            ref = {(abs(int(pari.numerator(p[0]))), int(pari.denominator(p[0]))) for p in pts if p[0] != 0}
            got = rec.get('_xy', set())
            n += 1
            if not ref <= got or (rec['status'] == 'empty' and ref):
                bad += 1; print('MISMATCH', A, B, D, rec['status'], ref - got)
print('triples', n, 'mismatches', bad)
assert bad == 0
