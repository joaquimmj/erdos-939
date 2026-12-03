# Evaluate the exact G1 relation found for Kubert N=6, t=-1/4 (E = [5/4,3/16,3/16,0,0], cond 30, rank 0)
# sections (monomials 1,x,x^2,x^3,y,xy) from g1_exact.py; relation 3*s0 - 128*s1 + 24*s3 - 27*s4 = 0
from sage.all import QQ, EllipticCurve, factor, PolynomialRing
E = EllipticCurve(QQ, [QQ(5)/4, QQ(3)/16, QQ(3)/16, 0, 0]); T = E(0, 0)
V = {0: [1,0,0,0,0,0], 1: [0,0,1,QQ(4)/3,-1,-QQ(8)/3], 3: [1,12,48,64,0,0], 4: [1,QQ(32)/3,QQ(1024)/27,QQ(4096)/81,QQ(128)/27,QQ(1024)/81]}
R = PolynomialRing(QQ, 'x,y'); x, y = R.gens(); mons = [1, x, x**2, x**3, y, x*y]
f = {k: sum(c*m for c, m in zip(v, mons)) for k, v in V.items()}
rel = 3*f[0] - 128*f[1] + 24*f[3] - 27*f[4]
Fe = y**2 + E.a1()*x*y + E.a3()*y - x**3 - E.a2()*x**2 - E.a4()*x - E.a6()
print('relation reduces to 0 mod curve equation:', (rel.reduce([Fe]) == 0) or rel % Fe == 0, rel)
print('torsion', E.torsion_subgroup().invariants(), 'rank', E.rank())
for j in range(1, 6):
    P = j*T; print(j, P, {k: f[k](P[0], P[1]) for k in f})
