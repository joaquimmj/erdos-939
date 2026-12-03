"""Exhaustive F_p search over iota-symmetric configurations (symenum.py lines (ex, st, sig, pi, val, d, pat)).
Labels fixed by pi take val (+-1); a pair (x, y = pi x), x < y, takes (z, 1/z), z running over all of F_p^* (collisions
allowed, classified afterwards). HIT = the four term vectors (values at t = 1..d+1) have rank 3 and the relation has all
four lambdas nonzero. Kinds: DISTINCT (all label values distinct), COMMON (after merging the four terms share a root,
0 included: reduction of a lower-degree / degenerate relation), MERGED (anything else: a genuine collision hit).
The lambda symmetry is not imposed (rank <= 3 is necessary for any relation): superset of the symmetric solutions.
usage: isymp.py p configs.txt [part nparts]   (resume: env OUT = output file, DONE ids skipped)"""
import sys, ast, os, itertools
import numpy as np
p = int(sys.argv[1]); part, npart = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
DONE = set()
if os.environ.get('OUT') and os.path.exists(os.environ['OUT']):
    DONE = {int(l.split()[1]) for l in open(os.environ['OUT']) if l.startswith('DONE ')}
inv = [0] + [pow(v, p - 2, p) for v in range(1, p)]

def det4(M):   # M: (n, 4, 4) int64 mod p -> det mod p (Laplace along the first row, entries < p < 2^7)
    def det3(A):
        return (A[:, 0, 0]*((A[:, 1, 1]*A[:, 2, 2] - A[:, 1, 2]*A[:, 2, 1]) % p)
                - A[:, 0, 1]*((A[:, 1, 0]*A[:, 2, 2] - A[:, 1, 2]*A[:, 2, 0]) % p)
                + A[:, 0, 2]*((A[:, 1, 0]*A[:, 2, 1] - A[:, 1, 1]*A[:, 2, 0]) % p)) % p
    s = 0
    for j in range(4):
        cols = [c for c in range(4) if c != j]
        s = s + (-1)**j * M[:, 0, j] * det3(M[:, 1:, :][:, :, cols])
    return s % p

def relation(R):  # R: (N, 4) ints -> (rank, lambdas) by Gaussian elimination mod p
    R = [list(map(int, r)) for r in R]; piv = {}; rk = 0
    for c in range(4):
        r = next((t for t in range(rk, len(R)) if R[t][c]), None)
        if r is None: continue
        R[rk], R[r] = R[r], R[rk]; iv = inv[R[rk][c]]; R[rk] = [x*iv % p for x in R[rk]]
        for t in range(len(R)):
            if t != rk and R[t][c]: f = R[t][c]; R[t] = [(x - f*y) % p for x, y in zip(R[t], R[rk])]
        piv[c] = rk; rk += 1
    if rk != 3: return rk, None
    fc = next(c for c in range(4) if c not in piv); lam = [0]*4; lam[fc] = 1
    for c, r in piv.items(): lam[c] = -R[r][fc] % p
    return rk, lam

for k, line in enumerate(open(sys.argv[2])):
    if k % npart != part or k in DONE: continue
    ex, st, sig, pi, val, d, pat = ast.literal_eval(line)
    L = 1 + max(x for t in st for x in t)
    pairs = sorted((x, pi[x]) for x in range(L) if pi[x] > x)
    P = len(pairs); N = d + 1
    assert N <= p - 1
    Z = np.array(list(itertools.product(range(1, p), repeat=P)), dtype=np.int64).reshape(-1, P)
    V = np.zeros((len(Z), L), dtype=np.int64)
    for x, v in val.items(): V[:, x] = v % p
    for j, (x, y) in enumerate(pairs): V[:, x] = Z[:, j]; V[:, y] = np.array(inv)[Z[:, j]]
    PWt = np.array([[pow(b, e, p) for e in range(32)] for b in range(p)], dtype=np.int64)
    def values(V, rows):   # term values at t = rows+1: (n, len(rows), 4)
        t = np.arange(1, N + 1, dtype=np.int64)[rows]
        T = np.empty((len(V), len(t), 4), dtype=np.int64)
        for i in range(4):
            col = np.broadcast_to(PWt[t % p, pat[i][0]][None, :], (len(V), len(t))).copy()
            for x, e in zip(st[i], pat[i][1]): col = col*PWt[(t[None, :] - V[:, x][:, None]) % p, e] % p
            T[:, :, i] = col
        return T
    m = det4(values(V, np.arange(4))) == 0     # filter on 4 points, then 4 more, then everything
    V = V[m]
    if N >= 8: V = V[det4(values(V, np.arange(4, 8))) == 0]
    T = values(V, np.arange(N)); m = np.ones(len(V), bool)
    nh = 0
    for s in np.nonzero(m)[0]:
        rk, lam = relation(T[s])
        if lam is None or 0 in lam: continue
        vals = [int(v) for v in V[s]]
        if len(set(vals)) == L: kind = 'DISTINCT'
        else:
            sets = [{vals[x] for x in st[i]} | ({0} if pat[i][0] > 0 else set()) for i in range(4)]
            kind = 'COMMON' if set.intersection(*sets) else 'MERGED'
        nh += 1
        if kind != 'COMMON': print('HIT', k, kind, 'roots', *vals, 'lam', *lam, flush=True)
    print('DONE', k, len(Z), nh, flush=True)
