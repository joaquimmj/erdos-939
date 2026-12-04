"""mod-p structure of one (pattern, chart) system: dimension, b-elimination, minimal associated primes (small ones)."""
import sys, time
from sage.all import GF, PolynomialRing, ideal
from gen import system
pat, chart, p = sys.argv[1], sys.argv[2], int(sys.argv[3])
names, eqs = system(pat, chart)
R = PolynomialRing(GF(p), names, order='degrevlex')
I = ideal([R(str(e)) for e in eqs])
t = time.time(); print('dim', I.dimension(), '%.1fs' % (time.time()-t), flush=True)
J = I.elimination_ideal([R(v) for v in names if v != 'b']); print('b-elim', J.gens(), flush=True)
if len(sys.argv) > 4:
    for P in I.minimal_associated_primes():
        print('PRIME dim', P.dimension(), [str(g)[:200] for g in P.gens()][:12], flush=True)
