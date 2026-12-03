"""Targeted V4 family F = Y^b P^5 (one root orbit, all exponents 5), n = deg P from argv, mod p, per-system alarm."""
import sys, os
sys.path.insert(0, '.')
from sage.all import GF, alarm, cancel_alarm
from v4scan import decide
p = 1000003
for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    for b in range(0, 6):
        if (5*n + b) % 2: continue
        for e1 in (1, -1):
            for e2 in (1, -1):
                try:
                    alarm(int(os.environ.get('TMO', 120)))
                    st, J, d, ne = decide(GF(p), ((5, n),), b, e1, e2); cancel_alarm()
                except BaseException as ex:
                    cancel_alarm(); print('TIMEOUT n=%d b=%d chi=(%d,%d)' % (n, b, e1, e2), flush=True); continue
                if st != 'EMPTY':
                    print(st, 'n=%d grp=((5, %d),) b=%d chi=(%d,%d) d=%d neq=%d dim=%d' % (n, n, b, e1, e2, d, ne, J.dimension()), flush=True)
                else:
                    print('empty n=%d b=%d chi=(%d,%d) d=%d neq=%d' % (n, b, e1, e2, d, ne), flush=True)
