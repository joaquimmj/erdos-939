"""Fast exact version of planes.py (Gaussian-integer arithmetic in numpy complex128: all entries are small
Gaussian integers, so products/sums are exact).  See planes.py for the theory.
Prints every class of b (no zero coordinate) with N(b) >= NMIN nodes, and 2-dim spans of eps vectors containing
>= NMIN eps (these would give 1-parameter families of planes with >= NMIN nodes).
usage: planes_fast.py [NMIN]"""
import sys, itertools
import numpy as np
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 5
mu4 = [1, 1j, -1, -1j]
E = np.array([(1,) + e for e in itertools.product(mu4, repeat=3)], dtype=complex)   # 64 x 4

def kernel3(A):
    """kernel of a 3x4 matrix: signed 3x3 minors"""
    return np.array([(-1) ** j * np.linalg.det(np.delete(A, j, axis=1)) for j in range(4)])

def canon(b):
    best = None
    for p in itertools.permutations(range(4)):
        c = b[list(p)]
        for s in itertools.product(mu4, repeat=4):
            d = c * np.array(s); d = d / d[0]
            key = tuple(np.round(np.concatenate([d.real, d.imag]), 9))
            if best is None or key < best: best = key
    return best

seen = {}; done = set()
for T in itertools.combinations(range(64), 3):
    b = np.round(kernel3(E[list(T)]))          # exact Gaussian integers
    if np.all(b == 0) or np.any(b == 0): continue
    z = tuple(np.nonzero(np.abs(E @ b) < 1e-9)[0]); n = len(z)
    if n >= NMIN and z not in done:
        done.add(z)
        k = canon(b)
        if k not in seen: seen[k] = (n, b)
fam = set()
for P in itertools.combinations(range(64), 2):
    A = E[list(P)]
    if np.linalg.matrix_rank(A) < 2: continue
    ins = [j for j in range(64) if np.linalg.matrix_rank(np.vstack([A, E[j]]), tol=1e-9) == 2]
    if len(ins) >= NMIN: fam.add(tuple(ins))
print('NMIN', NMIN, 'isolated classes', len(seen), 'families', len(fam))
for k, (n, b) in sorted(seen.items(), key=lambda kv: -kv[1][0]):
    b4 = b ** 4 / b[0] ** 4
    rat = np.allclose(b4.imag, 0)
    print(n, 'b =', b, ' b^4/b1^4 =', np.round(b4.real, 6) if rat else np.round(b4, 6), ' RATIONAL' if rat else '')
for f in sorted(fam): print('family', f, E[list(f)].tolist())
