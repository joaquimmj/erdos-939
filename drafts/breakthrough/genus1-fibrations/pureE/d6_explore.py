import sys; sys.argv=['x']
from sage.all import *
exec(open('torsion_hyperflex.py').read().split("for d in map")[0])
tv = QQ(-1)/4
b, c = kubert(6); b, c = b(tv), c(tv)
a = [1-c, -b, -b, 0, 0]
E = EllipticCurve(QQ, a); print(E, '\n j=', E.j_invariant(), 'cond', E.conductor(), 'disc', factor(E.discriminant()))
print('torsion', E.torsion_subgroup().invariants())
print('rank', E.rank(), 'gens', E.gens())
print('minimal model', E.minimal_model())
