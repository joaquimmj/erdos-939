# calibration: the sqrt(5) identity (K = 4) must be found; written in the iota-symmetric normalisation (rho = 5^(1/4))
import numpy as np, sys; sys.path.insert(0, '.')
from nsolve import setup, lm, validate
# terms: T1 = (t + 1/rho)^5 a=0 ; T3 = sigma(T1) = t (t + rho)^5 ; T2 = (t - 1/rho)^5 ; T4 = t (t - rho)^5
# labels: 0 = -1/rho (z0 = -rho^-1?), use pairs: label0 <-> label1 (values z, 1/z): z = -1/rho, 1/z = -rho; label2 <-> label3
st = ((0,), (2,), (1,), (3,)); sig = {0: 2, 2: 0, 1: 3, 3: 1}; pi = {0: 1, 1: 0, 2: 3, 3: 2}; val = {}
pat = ((0, (5,)), (0, (5,)), (1, (5,)), (1, (5,)))
terms, p = setup(st, sig, pi, val, 6, pat)
z, lam, res, T = lm(terms, p, 6, S=300, rng=np.random.default_rng(1))
ok = validate(terms, z, lam, T) & (res < 1e-10)
print('found', ok.sum(), 'of 300')
for s in np.where(ok)[0][:4]: print(z[s], z[s]**4, lam[s])
assert ok.sum() > 0 and np.allclose(sorted(abs(z[ok][:, 0]**4))[0], 1/5, rtol=1e-6) or np.allclose(abs(z[ok][0,0])**4, 5, rtol=1e-6) or np.allclose(abs(z[ok][0,0])**4, 0.2, rtol=1e-6)
