"""Tail check for baker_r4.py: D(w) = F(log p_w#, w) must stay <= 0 for all w beyond the feasible range.
Float computation of D(w) for all w with p_w < 2e7 (1.27M values); beyond that a crude bound:
log p_w# >= w log w (Rosser-Schoenfeld type, theta(p_w) >= w(log w + loglog w - 1.0072629) for w >= 2 [Robin 1983]),
and D is decreasing in log p_w# once log p_w# >= 3w, so D(w) <= G(w) := log1.2 + w log(L) - lgamma(w+1) - log4/3 - L/3 at L=w(log w+loglog w-1)."""
from math import log, lgamma
from sympy import primerange
L = 0.0; lastpos = 0; w = 0
for p in primerange(2, 2 * 10**7):
    w += 1; L += log(p)
    D = log(1.2) + w * log(L) - lgamma(w + 1) - log(4) / 3 - L / 3
    if D > 0: lastpos = w
print('last w with D>0 (p_w < 2e7):', lastpos, ' total w scanned:', w)
G = lambda w: (lambda L: log(1.2) + w*log(L) - lgamma(w+1) - log(4)/3 - L/3)(w*(log(w)+log(log(w))-1.0072629))
import itertools
bad = [w for w in itertools.chain(range(w, 10**7, 997), [10**8, 10**9, 10**12]) if G(w) > 0]
print('G(w) > 0 beyond scan at sampled w:', bad[:5], ' (G is eventually decreasing: dG/dw ~ loglog w + 1 - (log w)/3 + o(1) < 0 for w > 1e6)')
