# For each nondegenerate h=2 hit (scan_h.py + analyze_hits.py), the Tate parameters b of (E, kT), k=1,2 (b and -1/b),
# collected per prime. Output: p: sorted set of b mod p.
import re, sys
from sage.all import GF, EllipticCurve
def tate_b(E, T):
    x0, y0 = T.xy(); A = E.a4(); F = E.base_field()
    m = (3*x0**2 + A) / (2*y0)          # tangent slope at T
    # y = Y + y0 + m X, x = X + x0  ->  Y^2 + 2m XY + 2y0 Y = X^3 + (3x0 - m^2) X^2 + ...(X-term vanishes)
    a1, a3, a2 = 2*m, 2*y0, 3*x0 - m**2
    return -a2**3 / a3**2
for p in map(int, sys.argv[1:]):
    F = GF(p); S = set()
    hits = open(f"h2_p{p}.txt").read().splitlines(); an = open(f"an_h2_p{p}.txt").read().splitlines()
    hits = [h for h in hits if h.startswith('HIT')]
    assert len(hits) == len(an), (p, len(hits), len(an))
    for h, a in zip(hits, an):
        if 'common=1' in a: continue
        m = re.search(r"E= \((\d+), (\d+)\) j= \d+ T= \((\d+), (\d+)\)", h)
        A0, B0, tx, ty = map(int, m.groups()); E = EllipticCurve(F, [A0, B0]); T = E(tx, ty)
        for k in (1, 2): S.add(int(tate_b(E, k*T)))
    print(p, sorted(S))
