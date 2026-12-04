"""CRT + rational reconstruction of the monic radical of the b-characteristic polynomial from bp_*.txt (mod-p data).
usage: crt_b.py FILE    Prints the reconstructed radical, its factorisation over Q, and checks it against every prime."""
import sys
from sage.all import GF, QQ, ZZ, PolynomialRing, CRT_list, prod
lines = [l for l in open(sys.argv[1]) if 'factor-degrees' in l]
data = []
for l in lines:
    p, rest = l.split(':', 1); p = int(p)
    cs = [int(c) for c in rest.split('|')[0].split()]
    Rp = PolynomialRing(GF(p), 'b'); f = Rp(cs)
    rad = prod(g for g, e in f.factor())
    data.append((p, f.degree(), rad))
degs = {d.degree() for _, _, d in data}
assert len(degs) == 1, [(p, d.degree()) for p, _, d in data]
n = degs.pop()
used = data[:max(1, len(data) - 2)]; check = data[len(used):]   # last two primes kept for checking
ps = [p for p, _, _ in used]; M = ZZ(prod(ps))
coeffs = []
for i in range(n + 1):
    c = CRT_list([int(r[i]) for _, _, r in used], ps)
    coeffs.append(QQ(ZZ(c).rational_reconstruction(ZZ(M))))
Rq = PolynomialRing(QQ, 'b'); g = Rq(coeffs)
print('radical over Q (from %d primes):' % len(ps), g)
print('factors:', [(str(f), e) for f, e in g.factor()])
print('rational roots:', g.roots(QQ))
for p, _, r in check:
    print('check at p =', p, ':', 'OK' if PolynomialRing(GF(p), 'b')(g) == r else 'MISMATCH')
