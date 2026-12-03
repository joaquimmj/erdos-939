#!/home/user/sage-venv/bin/python
# sanity test of h0.py on known classes: line (1), conic (1), elliptic quartic (1), H - L (2), H (4), 2H (10), -L (0)
import re, pickle
from sage.all import vector, QQ, load
from h0 import kHminusB, setup, h0, X, hx, T, M
R, U, L, Fq = setup(11)
conic = vector(QQ, [int(a) for a in re.findall(r'-?\d+', [l for l in open('../classes_n2.txt') if l.startswith('CAND')][0].split(' x ')[1])])
Tq = T.change_ring(QQ); piv = Tq.pivots(); Tb = Tq.matrix_from_columns(piv)
wv = pickle.load(open('exact_elliptic_all.pkl', 'rb'))[0]; ell = Tb.solve_left(vector(QQ, [wv[k] for k in piv]))
tests = [('line', X.column(7), 1), ('conic', conic, 1), ('ell', ell, 1), ('H-L', hx - X.column(3), 2), ('H', hx, 4), ('2H', 2*hx, 10),
         ('conic+line meeting?', conic + X.column(0), None), ('2 conic', 2*conic, 1)]
for name, xf, expect in tests:
    kk, ee = kHminusB(xf); hh, J = h0(R, U, L, Fq, kk, ee)
    print(name, 'k', kk, 'h0', hh, 'expected', expect)
