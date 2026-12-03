# hit rate of the general LM solver on a config line (calibration)
import sys, ast, numpy as np
sys.path.insert(0, '.')
from nsolve import setup_general, lm, lm_vp, validate
import os
if os.environ.get("VP"): lm = lambda terms,p,d,iters,rng,z0: lm_vp(terms,p,d,iters=iters,rng=rng,z0=z0)
ex, st, d, pat = ast.literal_eval(open(sys.argv[1]).readline())
terms, p = setup_general(st, d, pat); S = int(sys.argv[2]); sig = float(sys.argv[3]); it = int(sys.argv[4])
rng = np.random.default_rng(7)
with np.errstate(all='ignore'):
    z0 = np.exp(rng.normal(0, sig, (S, p)))*np.exp(1j*rng.uniform(0, 2*np.pi, (S, p)))
    z, lam, res, T = lm(terms, p, d, iters=it, rng=rng, z0=z0)
    ok = (res < 1e-13) & validate(terms, z, lam, T, tol=1e-4)
print('hits', ok.sum(), 'of', S)
