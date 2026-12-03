"""Low-'cost' 4-term identities for r=5 (generalises search/identities.py: deficient exponents 1..4 allowed).
Terms: c * X^a * Y^b * prod_j F_j(X,Y)^e_j, homogeneous degree d, F_j fixed linear/quadratic forms.
Heuristic cost of a relation = sum over labels (X, Y, F_j) of deg(label)*(1 - 1/ceil(5/emin)), emin = min positive
exponent of that label over the 4 terms.  A 2-parameter family has ~T^(2-cost) solutions per dyadic range (heuristic):
cost < 2 => heuristically infinitely many r=5 solutions;  family F (Y (X^2+Y^2)^2) has cost 32/15 = 2.133.
Relations found mod p by hashing (pair (i,j) -> quotient by span, parallel images), then confirmed exactly.
usage: idcost.py d Cmax root1 root2 ...   (root p/q -> q t - p ; 'c0,c1,c2' -> c0 + c1 t + c2 t^2)"""
import sys, itertools, random
from fractions import Fraction as Fr
from math import ceil
import numpy as np
from sympy import Matrix

P = 2147483629  # prime < 2^31

def polymul(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): out[i+j] += x*y
    return out

def lcost(deg, e):
    return 0.0 if e == 0 else deg * (1 - 1/ceil(5/e)) if e < 5 else 0.0

def terms(d, R, Cmax):
    forms = [list(r) if isinstance(r, tuple) else [-r.numerator, r.denominator] for r in R]
    degs = [len(f) - 1 for f in forms]
    out = []
    for es in itertools.product(range(d+1), repeat=len(R)):
        D = sum(e*g for e, g in zip(es, degs))
        if D > d: continue
        c0 = sum(lcost(g, e) for g, e in zip(degs, es))
        if c0 >= Cmax: continue
        base = [1]
        for f, e in zip(forms, es):
            for _ in range(e): base = polymul(base, f)
        for a in range(d - D + 1):
            b = d - D - a
            if c0 + lcost(1, a) + lcost(1, b) >= Cmax: continue
            v = [0]*a + base; v = v + [0]*(d + 1 - len(v))
            out.append(((a, b) + es, v))
    return out, [1, 1] + degs

def relcost(labels, degs):
    c = 0.0
    for k, g in enumerate(degs):
        pos = [l[k] for l in labels if l[k] > 0]
        if pos: c += lcost(g, min(pos))
    return c

def relations(d, R, Cmax, seed=1):
    T, degs = terms(d, R, Cmax); n = len(T)
    rng = random.Random(seed); m = min(d + 1, 6)
    proj = np.array([[rng.randrange(P) for _ in range(d+1)] for _ in range(m)], dtype=object)
    W = np.array([[int(sum(int(c)*x for c, x in zip(pr, v)) % P) for pr in proj] for _, v in T], dtype=np.int64)
    if m < 4: return [], n
    tc = np.array([relcost([T[i][0]], degs) for i in range(n)])
    found = set()
    for i in range(n):
        for j in range(i+1, n):
            # annihilator of span(W_i, W_j) in F_P^m: solve via sympy-free Gaussian elimination mod P
            A = [[int(x) for x in W[i]], [int(x) for x in W[j]]]
            ann = annihilator(A, m)
            if ann is None: continue      # W_i, W_j dependent: 3-term or proportional, skip
            img = np.zeros((n, len(ann)), dtype=np.int64)
            for c, a in enumerate(ann):
                acc = np.zeros(n, dtype=np.int64)
                for k in range(m): acc = (acc + W[:, k] * a[k]) % P
                img[:, c] = acc
            sub = img[j+1:]
            nzm = sub != 0; has = nzm.any(axis=1)
            first = np.argmax(nzm, axis=1)
            piv = sub[np.arange(len(sub)), first]
            inv = modinv(np.where(has, piv, 1))
            key = (sub * inv[:, None]) % P
            idx = np.nonzero(has)[0]
            if len(idx) < 2: continue
            K = key[idx]
            order = np.lexsort(K.T[::-1]); Ks = K[order]
            same = np.all(Ks[1:] == Ks[:-1], axis=1)
            for h in np.nonzero(same)[0]:
                # group runs: collect run
                pass
            if not same.any(): continue
            run = [order[0]]
            groups = []
            for h in range(len(same)):
                if same[h]: run.append(order[h+1])
                else:
                    if len(run) > 1: groups.append(run)
                    run = [order[h+1]]
            if len(run) > 1: groups.append(run)
            for g in groups:
                for k, l in itertools.combinations(sorted(int(idx[x]) + j + 1 for x in g), 2):
                    found.add((i, j, k, l))
    out = []
    for q in found:
        labels = [T[i][0] for i in q]
        if any(min(l[k] for l in labels) > 0 for k in range(len(degs))): continue   # common root
        c = relcost(labels, degs)
        if c >= Cmax: continue
        M = Matrix([T[i][1] for i in q]).T
        ns = M.nullspace()
        if len(ns) != 1 or any(x == 0 for x in ns[0]): continue
        out.append((c, labels, [Fr(int(x.p), int(x.q)) for x in ns[0]]))
    return sorted(out), n

def modinv(a):
    r = np.ones_like(a); b = a % P; e = P - 2
    while e:
        if e & 1: r = (r * b) % P
        b = (b * b) % P; e >>= 1
    return r

def annihilator(A, m):
    """basis (m-2 vectors) of {a : a.A_r = 0} mod P, or None if rank < 2"""
    M = [row[:] for row in A]; piv = []
    r = 0
    for c in range(m):
        pr = next((k for k in range(r, 2) if M[k][c] % P), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]; inv = pow(M[r][c], P-2, P)
        M[r] = [x*inv % P for x in M[r]]
        for k in range(2):
            if k != r and M[k][c]: f = M[k][c]; M[k] = [(x - f*y) % P for x, y in zip(M[k], M[r])]
        piv.append(c); r += 1
        if r == 2: break
    if r < 2: return None
    free = [c for c in range(m) if c not in piv]
    basis = []
    for f in free:
        a = [0]*m; a[f] = 1
        for k, c in enumerate(piv): a[c] = (-M[k][f]) % P
        basis.append(a)
    return basis

def fmt(R, labels, co, degs):
    names = ['X', 'Y'] + [f'({r.denominator}X-{r.numerator}Y)' if not isinstance(r, tuple) else 'Q' + str(r) for r in R]
    return ' + '.join(f'({c})' + '*'.join(f'{nm}^{e}' for nm, e in zip(names, l) if e) for l, c in zip(labels, co)) + ' = 0'

if __name__ == '__main__':
    d = int(sys.argv[1]); Cmax = float(sys.argv[2])
    R = [tuple(int(x) for x in s.split(',')) if ',' in s else Fr(s) for s in sys.argv[3:]]
    rel, n = relations(d, R, Cmax)
    degs = [1, 1] + [1 if not isinstance(r, tuple) else len(r)-1 for r in R]
    print(f'd={d} roots={[str(r) for r in R]} terms={n} relations cost<{Cmax}: {len(rel)}', flush=True)
    for c, labels, co in rel: print(f'  cost={c:.3f}  ' + fmt(R, labels, co, degs))
