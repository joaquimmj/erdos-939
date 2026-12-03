#!/home/user/sage-venv/bin/python
# Orbit representatives (under coordinate permutations S4, which commute with Galois) of the effective Galois-fixed
# survivor classes, with their representation D = kH - sum e_s L_s.  Lines labelled (pairing P, i, j): b_i = zeta10^(2i+1),
# (i, j) = (2, 2) is the real line u_a = -u_b, u_c = -u_d (defined over Q).
import sys, pickle, re
from collections import Counter
from sage.all import vector, QQ
from h0 import kHminusB, X, hx
P = pickle.load(open('perms.pkl', 'rb'))
surv = pickle.load(open(sys.argv[1], 'rb')); h0f = sys.argv[2]
h0s = [int(l.split('=')[-1]) for l in open(h0f) if l.startswith('n ')]
lab = [(Pp, i, j) for Pp in range(3) for i in range(5) for j in range(5)]
def act(pm, w):
    u = [0]*75
    for s in range(75): u[pm[s]] = w[s]
    return tuple(u)
seen = set(); out = []
for (n, pa, s, w, xf), hh in zip(surv, h0s):
    if tuple(w) in seen: continue
    orb = {act(pm, tuple(w)) for pm in P['perm'].values()}
    seen |= orb
    kk, ee = kHminusB(xf)
    print('n', n, 'pa', pa, 'D2', s, 'h0_p', hh, 'S4-orbit', len(orb), '| D = %dH -' % kk, ' + '.join('%d*L%s' % (ee[t], lab[t]) for t in range(75) if ee[t]), flush=True)
