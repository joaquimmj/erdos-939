"""Decide systems with the lambda-free 'Wronskian-divisibility' ideal (mod p; EXACT=1 over Q):
  unknowns: the nonzero roots (label 0 -> 1); equations:
  (a) 4x4 minors of the coefficient matrix of T1..T4 (T4 in span(T1,T2,T3));
  (b) w = Wronskian(T1,T2,T3) (affine, d/dt) satisfies ord_P w >= rmin(o(P)) at t = 0 and at every root,
      and deg w <= 3d - 6 - rmin(o(infinity)).   (Pluecker / necessary for any relation, see notes.md)
  saturated by nonzero pairwise distinct roots.  Ideal = (1)  =>  no relation for this pattern.
usage: decide_wr.py infile (lines 'st loc d pat ...') [limit_seconds]"""
import sys, ast, re, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plucker import rmin
from sage.all import GF, QQ, PolynomialRing, matrix
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm
EXACT = os.environ.get('EXACT') == '1'
k = QQ if EXACT else GF(536870909)

def build(st, pat, d, use_minors=True, use_wr=True):
    L = 1 + max(x for t in st for x in t)
    names = ['r%d' % i for i in range(1, L)] + ['w']
    P = PolynomialRing(k, names); G = P.gens(); rts = [P(1)] + list(G[:L-1]); wv = G[L-1]
    T = PolynomialRing(P, 't'); t = T.gen()
    terms = []
    for i in range(4):
        a, es = pat[i]; f = t**a
        for x, e in zip(st[i], es): f *= (t - rts[x])**e
        terms.append(f)
    eqs = []
    if use_minors:
        cols = [f.list() for f in terms]; n = max(len(c) for c in cols)
        M = matrix(P, [[c[j] if j < len(c) else 0 for c in cols] for j in range(n)])
        eqs += M.minors(4)
    if use_wr:
        f1, f2, f3 = terms[:3]
        w = matrix(T, [[f1, f2, f3], [f1.derivative(), f2.derivative(), f3.derivative()],
                       [f1.derivative(2), f2.derivative(2), f3.derivative(2)]]).det()
        A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
        cw = w.list()
        eqs += cw[:rmin(tuple(A))]                                  # order at 0
        eqs += cw[3*d - 6 - rmin(tuple(B)) + 1:]                     # order at infinity
        for x in sorted(set(x for tt in st for x in tt)):
            o = tuple(dict(zip(st[i], pat[i][1])).get(x, 0) for i in range(4))
            m = rmin(o); ws = w(t + rts[x]).list()                   # Taylor expansion at the root
            eqs += ws[:m]
    s = P(1)
    for i in range(1, L):
        s *= rts[i]
        for j in range(i): s *= rts[i] - rts[j]
    eqs = [e for e in eqs if e != 0]
    return P.ideal(eqs + [1 - wv*s])

def is_one(I):
    return any(g.is_constant() and g != 0 for g in I.groebner_basis('libsingular:slimgb'))

if __name__ == '__main__':
    if sys.argv[1] == 'test':
        # sqrt5 identity: must NOT be (1).  ((0,),(1,),(2,),(3,)), a=(0,0,1,1), all e=5, d=6
        st = ((0,), (1,), (2,), (3,)); pat = ((0, (5,)), (0, (5,)), (1, (5,)), (1, (5,)))
        t0 = time.time(); print('sqrt5 pattern ideal is (1)?', is_one(build(st, pat, 6)), f'{time.time()-t0:.1f}s')
        I = build(st, pat, 6); print('dim', I.dimension())
        sys.exit()
    lim = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    for l in open(sys.argv[1]):
        m = re.match(r'(\(.*?\)\)) (\d+) (\d+) (\(.*?\)\)\)) ', l)
        st = ast.literal_eval(m[1]); loc = int(m[2]); d = int(m[3]); pat = ast.literal_eval(m[4])
        t0 = time.time()
        try:
            alarm(lim); r = 'ONE' if is_one(build(st, pat, d, use_minors=os.environ.get("MIN","1")=="1")) else 'NOTONE'; cancel_alarm()
        except AlarmInterrupt: r = 'TIMEOUT'
        print(r, m[1], loc, d, pat, f'{time.time()-t0:.1f}s', flush=True)
