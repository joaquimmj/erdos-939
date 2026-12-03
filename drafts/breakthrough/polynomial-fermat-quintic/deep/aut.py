#!/home/user/sage-venv/bin/python
# Exact permutation actions on the 75 lines of F (same line order as ../lines.py):
#  - diagonal automorphisms g_k = diag(zeta5^k0..k3) (zeta5 = zeta10^2), u -> g u
#  - coordinate permutations
#  - Galois sigma_m : zeta10 -> zeta10^m (m = 3, 7, 9)
# computed by exact echelon forms over Q(zeta10).  Then: closure of the 90 exact elliptic-quartic classes
# (../exact_elliptic_classes.pkl) under Aut(F) = <diag, permutations>; compare with the 2250 open pa=1 classes.
import re, itertools, pickle
from sage.all import CyclotomicField, matrix
K = CyclotomicField(10); z = K.gen(); B = [z**(2*k+1) for k in range(5)]
pairs = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
lines = []
for P, ((a, b), (c, d)) in enumerate(pairs):
    for i in range(5):
        for j in range(5):
            r1 = [0]*4; r1[a] = 1; r1[b] = -B[i]; r2 = [0]*4; r2[c] = 1; r2[d] = -B[j]
            lines.append(matrix(K, [r1, r2]).echelon_form())
def perm_of(g):          # u -> g u ; line {R u = 0} -> {R g^-1 u = 0}; returns pm with L_s -> L_pm[s]
    gi = g.inverse(); return [lines.index((L * gi).echelon_form()) for L in lines]
def perm_gal(m):
    return [lines.index(L.apply_map(lambda x: x.galois_conjugate() if False else K(x.polynomial()(z**m))).echelon_form()) for L in lines]
diag = {}
for k in itertools.product(range(5), repeat=4):
    if k[0] != 0: continue
    diag[k] = perm_of(matrix.diagonal(K, [z**(2*e) for e in k]))
perm = {}
for s in itertools.permutations(range(4)):
    perm[s] = perm_of(matrix(K, 4, 4, lambda i, j: 1 if s[i] == j else 0))
gal = {m: perm_gal(m) for m in (1, 3, 7, 9)}
assert gal[1] == list(range(75))
# cross-check sigma_3 against ../galois_classes.py kmap
lab = [(P, i, j) for P in range(3) for i in range(5) for j in range(5)]
km = lambda m, k: ((m*(2*k+1)) % 10 - 1)//2
assert gal[3] == [lab.index((P, km(3, i), km(3, j))) for (P, i, j) in lab]
pickle.dump({'diag': diag, 'perm': perm, 'gal': gal}, open('perms.pkl', 'wb'))
print('saved perms: diag', len(diag), 'perm', len(perm))
def act(pm, w):
    u = [0]*75
    for s in range(75): u[pm[s]] = w[s]
    return tuple(u)
gens = [diag[(0, 1, 0, 0)], diag[(0, 0, 1, 0)], diag[(0, 0, 0, 1)], perm[(1, 0, 2, 3)], perm[(1, 2, 3, 0)]]
E90 = [tuple(w) for w in pickle.load(open('../exact_elliptic_classes.pkl', 'rb'))]
orb = set(E90); front = list(E90)
while front:
    v = front.pop()
    for pm in gens:
        u = act(pm, v)
        if u not in orb: orb.add(u); front.append(u)
open4 = set(tuple(int(x) for x in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' ')))
            for l in open('../open_n4.txt') if l.startswith('CAND pa 1'))
print('exact classes 90 ->', len(E90), 'Aut-closure', len(orb), ' open pa1 classes', len(open4), ' closure == open:', orb == open4)
pickle.dump(sorted(orb), open('exact_elliptic_all.pkl', 'wb'))
