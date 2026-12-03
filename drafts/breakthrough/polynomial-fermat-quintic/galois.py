#!/home/user/sage-venv/bin/python
# Gal(Q(zeta10)/Q) acts on the 75 lines (b_k = zeta10^(2k+1) -> zeta10^(m(2k+1))).  A curve defined over Q on a
# diagonal quintic S(a) (a in Q^4), transported to F by u_i = a_i^(1/5) x_i with REAL fifth roots, has a class fixed by
# every sigma in Gal(Qbar/Q(a^(1/5))); these restrict onto all of Gal(Q(zeta10)/Q) (Q(a^(1/5)) cap Q(zeta5) = Q, the
# former having 5-power degree... precisely: [Q(zeta5):Q] = 4 is prime to 5), and act on lines by plain conjugation.
# So the class must be fixed by this action.  Counts Galois-fixed classes among candidate files.
import sys, re
lines = [(P, i, j) for P in range(3) for i in range(5) for j in range(5)]
def kmap(m, k):
    e = (m*(2*k+1)) % 10; return (e - 1)//2
perms = {}
for m in (3, 7, 9):
    perms[m] = [lines.index((P, kmap(m, i), kmap(m, j))) for (P, i, j) in lines]
for fn in sys.argv[1:]:
    tot = 0; fixed = {3: 0, 7: 0, 9: 0}; allfix = []
    for l in open(fn):
        if not l.startswith('CAND'): continue
        w = tuple(int(a) for a in re.findall(r'-?\d+', l.split(' x ')[0].split('fam0')[1].replace('fam1', ' ').replace('fam2', ' ')))
        tot += 1; ok = True
        for m, pm in perms.items():
            u = [0]*75
            for s in range(75): u[pm[s]] = w[s]
            if tuple(u) == w: fixed[m] += 1
            else: ok = False
        if ok: allfix.append(l.strip()[:300])
    print(fn, 'classes', tot, 'fixed by m=3,7,9 (9 = complex conj):', fixed, 'fixed by all:', len(allfix))
    for a in allfix[:5]: print('   ', a)
