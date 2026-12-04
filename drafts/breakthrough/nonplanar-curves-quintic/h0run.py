#!/home/user/sage-venv/bin/python
# h0 mod p (semicontinuity: h0 over C <= h0_p) of selected survivor classes, using h0.py of
# ../polynomial-fermat-quintic/deep (earlier agent).  Usage: h0run.py survfile p n pa D2
import sys, pickle, time
D0 = '/home/user/erdos-939/drafts/breakthrough/polynomial-fermat-quintic/deep'; sys.path.insert(0, D0)
import os; here = os.getcwd(); os.chdir(D0)
from h0 import kHminusB, setup, h0
surv = pickle.load(open(sys.argv[1], 'rb')); p = int(sys.argv[2]); key = tuple(int(a) for a in sys.argv[3:6])
R, U, L, Fq = setup(p)
for (n, pa, s, w, xf) in surv:
    if (n, pa, s) != key: continue
    t0 = time.time(); kk, ee = kHminusB(xf); hh, J = h0(R, U, L, Fq, kk, ee)
    print('n', n, 'pa', pa, 'D2', s, 'k', kk, 'sum e', sum(ee), 'mult', max(ee), 'h0 mod', p, '=', hh, ' %.0fs' % (time.time()-t0), flush=True)
    pickle.dump((n, pa, s, w, xf, kk, ee, hh), open(here + '/h0_%d_%d_%d_%d.pkl' % (n, pa, s, abs(hash(tuple(w))) % 10**6), 'wb'))
