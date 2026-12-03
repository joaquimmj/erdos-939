"""soundness of local4: whenever local4(A,B,C) is False, some p | 2ABC admits no (x,y,z) mod p^k (p^k = 128, 729, 625, 343)
with A x^4 + B y^4 = C z^4 mod p^k, rad(A)|x etc., and the coprimality pattern (p divides at most one of the 3 terms; for
p = 2 exactly one).  Also counts agreement in the other direction (local4 True while brute says impossible = weaker test)."""
from fermat4 import local4, ff4, factor
from math import gcd
M = {2: 128, 3: 729, 5: 625, 7: 343}
def brute(A, B, C, p):
    m = M[p]
    def dv(n, x): return x % p == 0 if n % p == 0 else True
    zs = {}
    for z in range(m):
        if dv(C, z): zs.setdefault(C * z**4 % m, []).append(z % p == 0)
    for x in range(m):
        if not dv(A, x): continue
        for y in range(m):
            if not dv(B, y): continue
            for zdiv in zs.get((A * x**4 + B * y**4) % m, []):
                nd = [A * x**4 % p == 0, B * y**4 % p == 0, zdiv or C % p == 0]
                if sum(nd) > 1: continue
                if p == 2 and sum(nd) != 1: continue
                return True
    return False
F = [n for n in range(1, 50) if ff4(n)[1] == 1 and all(p <= 7 for p, _ in factor(n))]
bad = weaker = tot = 0
for A in F:
    for B in F:
        for C in F:
            if gcd(A, B) > 1 or gcd(A, C) > 1 or gcd(B, C) > 1: continue
            tot += 1
            ps = sorted({2} | {p for p, _ in factor(A * B * C)})
            br = all(brute(A, B, C, p) for p in ps)
            l4 = local4(A, B, C)
            if not l4 and br: bad += 1; print('UNSOUND', A, B, C)
            if l4 and not br: weaker += 1
print(f'{tot} triples: unsound {bad}, local4 weaker than brute mod p^k in {weaker}')
