"""Exact decision over Q of iota-symmetric (t -> 1/t) configurations written by symenum.py (lines (ex, st, sig, pi, val, d, pat)).
Roots: fixed labels = val (+1/-1), label pairs (z_k, zi_k) with z_k zi_k = 1. lambda_2..4 left free (lambda_1 = 1): an
identity whose root set is iota-stable is found whether or not the lambdas are. Saturation: roots pairwise distinct
(nonzero automatically), lambdas nonzero. (1) => no identity with these symmetric roots.
usage: isym_exact.py cfg out [maxsec [part nparts]]"""
import sys, ast, time
from sage.all import QQ, PolynomialRing
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
fin, fout = sys.argv[1], sys.argv[2]; MAXSEC = float(sys.argv[3]) if len(sys.argv) > 3 else 60
part, npart = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
out = open(fout, 'a'); t0 = time.time(); n = nsurv = nto = 0; rings = {}
for k, line in enumerate(open(fin)):
    if k % npart != part: continue
    ex, st, sig, pi, val, d, pat = ast.literal_eval(line)
    L = 1 + max((x for t in st for x in t), default=-1)
    pairs = sorted((x, pi[x]) for x in range(L) if pi[x] > x); np_ = len(pairs)
    if np_ not in rings:
        P = PolynomialRing(QQ, ['z%d' % j for j in range(np_)] + ['y%d' % j for j in range(np_)] + ['l2', 'l3', 'l4', 'w'])
        rings[np_] = (P, PolynomialRing(P, 't').gen())
    P, tt = rings[np_]; G = P.gens()
    v = {x: P(c) for x, c in val.items()}
    for j, (x, y) in enumerate(pairs): v[x] = G[j]; v[y] = G[np_ + j]
    lam = [P(1), G[2*np_], G[2*np_ + 1], G[2*np_ + 2]]
    F = 0
    for i in range(4):
        f = lam[i]*tt**pat[i][0]
        for x, e in zip(st[i], pat[i][1]): f *= (tt - v[x])**e
        F += f
    sat = lam[1]*lam[2]*lam[3]; vals = list(v.values())
    for a in range(len(vals)):
        for b in range(a): sat *= vals[a] - vals[b]
    eqs = [c for c in F.list() if c != 0] + [G[j]*G[np_ + j] - 1 for j in range(np_)] + [1 - G[-1]*sat]
    n += 1
    try:
        alarm(MAXSEC); gb = P.ideal(eqs).groebner_basis('libsingular:slimgb'); cancel_alarm()
    except AlarmInterrupt:
        nto += 1; out.write(f'TIMEOUT {k} {line.strip()}\n'); out.flush(); continue
    if any(g.is_constant() and g != 0 for g in gb): continue
    nsurv += 1; out.write(f'SURVIVOR {k} {line.strip()} gb={list(gb)[:10]}\n'); out.flush()
out.write(f'FINISHED {fin} part {part}/{npart}: {n} systems, {nsurv} survivors, {nto} timeouts, {time.time()-t0:.0f}s\n')
