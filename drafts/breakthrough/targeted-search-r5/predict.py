"""Heuristic (Hardy-Littlewood style) prediction of the number of solutions of a+b+c = e,
a<=b<=c, all r-powerful (>1), gcd(a,b,c)=1, e in [E0, E1].
  expected = Sgamma * sum_{ordered triples} f(a+b+c) / 6
f(n): smoothed empirical density of r-powerful numbers near n (from the exact list).
Sgamma = prod_p sigma_p, local factor from the p-adic model of a random r-powerful number
(v_p = 0 w.p. ~1, v_p = k >= r w.p. ~ p^{-k/r}), see notes.  HEURISTIC ONLY.
usage: python3 predict.py r X [E0]  (list of r-powerful numbers up to X; predictions per decade)"""
import sys, bisect, numpy as np
sys.path.insert(0, '/home/user/erdos-939/search')
from rpow import rpowerful, primes_upto

def sigma(p, r):
    Z = 1 + p**-1 / (1 - p**(-1/r)); pi0 = 1/Z; pi1 = 1 - pi0
    lam0 = pi0 / (1 - 1/p)                       # P(r-pow | v_p=0) / f
    Lam = p**(r-1) / (Z * (1 - p**(-1/r)))       # E[P(r-pow | v_p=v) / f | v >= r], digits uniform
    q2, z2 = (p-2)/(p-1), 1/(p**(r-1)*(p-1))
    q3 = 1 - (p-2)/(p-1)**2; z3 = (p-2)/((p-1)**2 * p**(r-1))
    return (3*pi0*pi1**2*lam0 + 3*pi0**2*pi1*(q2*lam0 + z2*Lam) + pi0**3*(q3*lam0 + z3*Lam))

def singular(r, P=10**6):
    s = 1.0
    for p in primes_upto(P): s *= sigma(p, r)
    return s

if __name__ == '__main__':
    r = int(sys.argv[1]); X = int(float(sys.argv[2])); E0 = float(sys.argv[3]) if len(sys.argv) > 3 else 1e6
    L = [n for n in rpowerful(r, X) if n > 1]; Lf = np.array(L, dtype=float); lg = np.log(Lf)
    k = 1.25
    def f(e):   # smoothed density near e (needs e*k <= X)
        return (np.searchsorted(Lf, e*k) - np.searchsorted(Lf, e/k)) / (e*(k - 1/k))
    nb = 2500; edges = np.linspace(np.log(L[0]) - 1e-9, np.log(X) + 1e-9, nb + 1)
    idx = np.searchsorted(edges, lg) - 1
    H = np.bincount(idx, minlength=nb).astype(float); V = np.bincount(idx, weights=Lf, minlength=nb)
    nz = H > 0; vals = V[nz] / H[nz]; w = H[nz]
    def conv(vals1, w1, vals2, w2):
        s = (vals1[:, None] + vals2[None, :]).ravel(); ww = (w1[:, None] * w2[None, :]).ravel()
        keep = s <= X; s, ww = s[keep], ww[keep]
        j = np.searchsorted(edges, np.log(s)) - 1
        Hs = np.bincount(j, weights=ww, minlength=nb); Vs = np.bincount(j, weights=ww * s, minlength=nb)
        m = Hs > 0; return Vs[m] / Hs[m], Hs[m]
    v2, w2 = conv(vals, w, vals, w); v3, w3 = conv(v2, w2, vals, w)
    S = singular(r)
    ok = (v3 * k <= X) & (v3 >= E0)
    contrib = w3[ok] * f(v3[ok]) / 6 * S
    print(f'r={r} X={X:.3g} N={len(L)} singular series={S:.4f} (sigma_2={sigma(2,r):.4f}, sigma_3={sigma(3,r):.4f})')
    dec = np.floor(np.log10(v3[ok])).astype(int); tot = 0
    for d in range(dec.min(), dec.max() + 1):
        c = contrib[dec == d].sum(); tot += c; print(f'  e in [1e{d},1e{d+1}): expected {c:.4f}   cumulative {tot:.4f}')
    # tail beyond the top: fit expected-per-decade ~ A * 10^{-beta d} on the top 4 decades
    ds = np.arange(dec.max() - 4, dec.max()); ys = np.array([contrib[dec == d].sum() for d in ds])
    beta, lnA = np.polyfit(ds, np.log10(ys), 1); beta = -beta
    print(f'  fitted decay per decade: 10^-{beta:.3f}; tail beyond 1e{dec.max()} ~ {ys[-1]*10**(-beta)/(1-10**(-beta)):.4f}'
          f' (alpha=1/r law: {ys[-1]*10**(-1/r)/(1-10**(-1/r)):.4f})')
