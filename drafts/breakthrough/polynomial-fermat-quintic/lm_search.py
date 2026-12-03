#!/home/user/sage-venv/bin/python
# Numerical search (over C) for f^5+g^5+h^5+k^5 = 0, f,g,h,k binary forms of degree n.
# Gauge: f(0)=0, g has root at infinity (top coeff 0), h(1)=0, k top coeff = 1.
# Levenberg-Marquardt from random starts; reports zero-residual, non-degenerate solutions.
# Usage: lm_search.py n starts seed
import sys, numpy as np
from scipy.optimize import least_squares
n, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
def pw5(c):  # coeffs low->high
    c2 = np.convolve(c, c); c4 = np.convolve(c2, c2); return np.convolve(c4, c)
NV = 4*(n+1) + 3
L = rng.normal(size=(4, n+1)) + 1j*rng.normal(size=(4, n+1))  # random normalising functionals
def unpack(x, mult=False):
    z = x[:len(x)//2] + 1j*x[len(x)//2:]
    fs = [z[i*(n+1):(i+1)*(n+1)] for i in range(4)]
    return (fs, list(z[4*(n+1):]) + [1]) if mult else fs
def res(x):
    fs, m = unpack(x, True); f, g, h, k = fs
    r = list(sum(mi*pw5(q) for mi, q in zip(m, fs)))
    r += [f[0], g[n], np.polyval(h[::-1], 1.0)] + [L[i] @ fs[i] - 1 for i in range(4)]
    r = np.array(r); return np.concatenate([r.real, r.imag])
def degenerate(fs):
    global MM
    P = [mi*pw5(q) for mi, q in zip(MM, fs)]
    for i in range(4):
        for j in range(i+1, 4):
            if np.linalg.norm(P[i] + P[j]) < 1e-6 * max(1, np.linalg.norm(P[i])): return 'pair'
    # common root of all four / gcd: check rank of Sylvester-ish via roots of k
    for r in np.roots(fs[3][::-1]):
        if all(abs(np.polyval(q[::-1], r)) < 1e-6 for q in fs[:3]): return 'commonroot'
    if np.linalg.matrix_rank(np.array(fs), tol=1e-7) < 4: return 'planar'
    return None
found = []
for s in range(starts):
    x0 = rng.normal(size=2*NV) * rng.choice([0.5, 1, 2])
    sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    r = np.linalg.norm(res(sol.x))
    if r < 1e-10:
        fs, MM = unpack(sol.x, True); d = degenerate(fs)
        found.append(d)
        if d is None or n <= 2:
            print('SOL', s, r, d, [np.round(q, 6).tolist() for q in fs], np.round(MM, 6).tolist(), flush=True)
from collections import Counter
print('starts', starts, 'zero-residual', len(found), Counter(found))
