"""Mod-p decision of t -> -t symmetric K-configurations (same systems as negsym.py), exhaustive over F_p.
Unknowns z_1.. (one per root pair, z_0 = 1) run over F_p^* with z_i != +-z_j; columns = one per term orbit
(T_i + s T_sigma(i)); HIT = column rank < #orbits with a kernel vector whose entries are all nonzero (rank = #orbits - 1).
An identity over Q appears at every p outside a finite set; over a number field F at every p with a degree-1 prime in F.
usage: negmodp.py R K p part nparts out [keysfile]   (keysfile: only systems whose key is listed (TIMEOUT lines))"""
import sys, ast, itertools, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from symenum import structures
from negsym import sym_data, patterns

def rank_kernel(M, p):
    """M: (N, rows, m) int64 batch. returns rank (N,) and, for rank == m-1, a kernel vector (N, m) (else zeros)"""
    M = M.copy() % p; N, R, m = M.shape
    rank = np.zeros(N, int); piv = -np.ones((N, m), int)
    for c in range(m):
        # pivot row: first row >= rank with nonzero entry in column c
        rows = np.arange(R)[None, :]
        cand = (M[:, :, c] != 0) & (rows >= rank[:, None])
        has = cand.any(1); r = np.where(has, cand.argmax(1), 0)
        idx = np.nonzero(has)[0]
        if len(idx):
            rr = rank[idx]; rp = r[idx]
            tmp = M[idx, rp, :].copy(); M[idx, rp, :] = M[idx, rr, :]; M[idx, rr, :] = tmp
            iv = pow_mod(M[idx, rr, c], p - 2, p)
            M[idx, rr, :] = M[idx, rr, :] * iv[:, None] % p
            f = M[idx, :, c].copy(); f[np.arange(len(idx)), rr] = 0
            M[idx] = (M[idx] - f[:, :, None] * M[idx, rr, :][:, None, :]) % p
            piv[idx, c] = rr; rank[idx] += 1
    ker = np.zeros((N, m), np.int64)
    sel = rank == m - 1
    if sel.any():
        fc = (piv[sel] < 0).argmax(1); k = np.zeros((sel.sum(), m), np.int64); ii = np.arange(sel.sum())
        k[ii, fc] = 1
        Ms = M[sel]
        for c in range(m):
            pc = piv[sel, c]; ok = pc >= 0
            k[ok, c] = (-Ms[ii[ok], pc[ok], fc[ok]]) % p
        ker[sel] = k
    return rank, ker

def pow_mod(a, e, p):
    r = np.ones_like(a); b = a % p
    while e:
        if e & 1: r = r * b % p
        b = b * b % p; e >>= 1
    return r

def decide(st, sig, pi, d, pat, eps, p):
    L = 1 + max(x for t in st for x in t)
    pairs = sorted((x, pi[x]) for x in range(L) if pi[x] > x)
    tos = [i for i in range(4) if sig[i] >= i]
    nz = len(pairs) - 1
    B = [d - pat[i][0] - sum(pat[i][1]) for i in range(4)]
    T = np.arange(d + 1, dtype=np.int64)
    hits = []
    # all tuples (z1..z_nz) of F_p^*, batch over the last coordinate
    nb = nz if (p - 1) ** nz <= 20000 else min(nz, 2)   # batch over the last nb coordinates
    tail = np.array(list(itertools.product(range(1, p), repeat=nb)), np.int64).reshape(-1, nb) if nb else np.zeros((1, 0), np.int64)
    for pre in itertools.product(range(1, p), repeat=nz - nb):
        Z = np.empty((len(tail), nz + 1), np.int64); Z[:, 0] = 1; Z[:, 1:1 + nz - nb] = pre; Z[:, 1 + nz - nb:] = tail
        # distinctness: z_i != +-z_j, nonzero
        ok = np.ones(len(Z), bool)
        for i in range(Z.shape[1]):
            for j in range(i):
                ok &= (Z[:, i] != Z[:, j]) & ((Z[:, i] + Z[:, j]) % p != 0)
        ok &= (2 * Z[:, 0]) % p != 0
        Z = Z[ok]
        if not len(Z): continue
        val = np.empty((len(Z), L), np.int64)
        for k, (x, y) in enumerate(pairs): val[:, x] = Z[:, k]; val[:, y] = (-Z[:, k]) % p
        cols = []
        for i in tos:
            def term(j):
                v = pow_mod(np.broadcast_to(T, (len(Z), d + 1)).copy(), pat[j][0], p)
                for x, e in zip(st[j], pat[j][1]): v = v * pow_mod((T[None, :] - val[:, x][:, None]) % p, e, p) % p
                return v
            c = term(i)
            if sig[i] != i: c = (c + eps * (-1) ** (d - B[i]) * term(sig[i])) % p
            cols.append(c)
        M = np.stack(cols, 2)
        rank, ker = rank_kernel(M, p)
        m = len(tos)
        for n in np.nonzero(rank < m)[0]:
            good = rank[n] == m - 1 and (ker[n] != 0).all()
            hits.append(('HIT' if good else 'DEGEN', list(map(int, Z[n])), list(map(int, ker[n]))))
    return hits

if __name__ == '__main__':
    R, K, p, part, npart = map(int, sys.argv[1:6]); out = open(sys.argv[6], 'a')
    keys = None
    if len(sys.argv) > 7:
        keys = {l.split(' ', 1)[1].strip() for l in open(sys.argv[7]) if l.startswith('TIMEOUT')}
    import os; SKIP = int(os.environ.get('SKIP', 0))
    n = nh = 0; t0 = time.time()
    for nst, st in enumerate(structures(K)):
        if nst % npart != part: continue
        for sig, pi in sym_data(st):
            for d, pat in patterns(st, sig, pi, R, K):
                B = [d - pat[i][0] - sum(pat[i][1]) for i in range(4)]
                for eps in (1, -1):
                    if any(sig[i] == i and (-1) ** (d - B[i]) != eps for i in range(4)): continue
                    key = str((st, tuple(sorted(sig.items())), tuple(sorted(pi.items())), d, pat, eps))
                    if keys is not None and key not in keys: continue
                    n += 1
                    if n <= SKIP: continue
                    if time.time() - t0 > 1000: out.write(f'CHECKPOINT {n-1}\n'); out.close(); sys.exit(3)
                    if n % 50 == 0: out.write(f'PROGRESS {n} {time.time()-t0:.0f}s\n')
                    for h in decide(st, sig, pi, d, pat, eps, p):
                        if h[0] == 'HIT': nh += 1
                        out.write(f'{h[0]} {key} z={h[1]} lam={h[2]}\n')
                    out.flush()
    out.write(f'FINISHED p={p} part={part}/{npart}: {n} systems, {nh} hits, {time.time()-t0:.0f}s\n')
