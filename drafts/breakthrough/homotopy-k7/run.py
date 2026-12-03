"""usage: run.py configs.txt out.txt [S] [part nparts]   -- solve each configuration numerically, log valid solutions"""
import sys, ast, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from nsolve import setup, setup_general, lm, validate, refine
fin, fout = sys.argv[1], sys.argv[2]; S = int(sys.argv[3]) if len(sys.argv) > 3 else 200
part, npart = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, 1)
import os; ITERS = int(os.environ.get('ITERS', 150)); SIG = float(os.environ.get('SIG', 1.0))
rng = np.random.default_rng(12345)
out = open(fout, 'a'); t0 = time.time(); n = nsol = 0
for k, line in enumerate(open(fin)):
    if k % npart != part: continue
    cfg = ast.literal_eval(line)
    if len(cfg) == 7: ex, st, sig, pi, val, d, pat = cfg; terms, p = setup(st, sig, pi, val, d, pat)
    else: ex, st, d, pat = cfg; terms, p = setup_general(st, d, pat)
    with np.errstate(all='ignore'):
        z0 = np.exp(rng.normal(0, SIG, (S, p)))*np.exp(1j*rng.uniform(0, 2*np.pi, (S, p)))
        z, lam, res, T = lm(terms, p, d, iters=ITERS, rng=rng, z0=z0)
        ok = (res < 1e-13) & validate(terms, z, lam, T, tol=1e-4)
    n += 1
    if ok.any():
        nsol_raw = int(ok.sum())
        sols = []; tried = set()
        for s in np.where(ok)[0][:400]:
            key = tuple(np.round(np.concatenate([z[s], lam[s]]), 6))
            if key in sols or key in tried or len(tried) >= 8: continue
            tried.add(key)
            zr, lr, rr, sn = refine(terms, p, d, z[s], lam[s])
            if rr < 1e-45 and max(abs(complex(a) - b) for a, b in zip(zr, z[s])) < 1e-6: sols.append(key)
        if not sols:
            out.write(f'SPURIOUS {k} raw={nsol_raw}\n'); out.flush(); continue
        nsol += 1
        out.write(f'SOL {k} {line.strip()} nsols={len(sols)} best={res[ok].min():.2e}\n')
        for key in sols[:20]: out.write(f'  z,lam = {[complex(c) for c in key]}\n')
        out.flush()
    if n % 20 == 0: out.write(f'PROGRESS {k} {n} configs {nsol} with solutions {time.time()-t0:.0f}s\n'); out.flush()
out.write(f'FINISHED {n} configs, {nsol} with valid solutions, {time.time()-t0:.0f}s\n')
