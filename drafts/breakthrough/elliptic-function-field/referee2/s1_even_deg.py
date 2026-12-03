# referee2: on component b=m1+m3+1 for (1,4),(2,3): check s3 = c * (s1 o iota), i.e. odd parts opposite-proportional (degenerate A3 = iota A1)
import os
from sage.all import QQ, PolynomialRing, matrix
os.chdir('..')
exec(open('h2_sym.py').read().split("q0a, q1a")[0].replace("k1, k3 = int(sys.argv[1]), int(sys.argv[2])", "k1, k3 = 1, 1"))
T = PolynomialRing(QQ, ['b', 'm1', 'm3'])
for k1,k3 in [(1,4),(2,3)]:
    _, qa = P1_of(k1, m1); _, qc = P1_of(k3, m3)
    M = matrix(T, [[T(qa[i]) for i in range(4)], [T(qc[i]) for i in range(4)]])
    I = T.ideal([T('b-m1-m3-1')])
    print((k1,k3), 'odd 2x2 minors vanish on component:', all(I.reduce(e)==0 for e in M.minors(2)))
