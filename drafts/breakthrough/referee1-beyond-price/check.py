from sage.all import *
R=PolynomialRing(QQ,'x,y'); x,y=R.gens()
F=y**2+x*y+y/2-x**3-x**2/2
f1=2*x**4+2*x**3-4*x**2*y+x**2-2*x*y-y; f2=(2*x+1)**4
f3=4*x**4+12*x**3+8*x**2*y+10*x**2+4*x*y+4*x+2*y+1
print('identity', (1-4*f1+f2-2*f3).reduce([F]))
E=EllipticCurve(QQ,[1,QQ(1)/2,QQ(1)/2,0,0]); print(E.minimal_model().a_invariants(),E.conductor(),E.torsion_subgroup().invariants(),E.rank(), E.analytic_rank())
T=E(0,0); print('T order',T.order())
# divisor check: f_k vanish only at kT with order 8
I=R.ideal([F]); 
for k,f in [(1,f1),(2,f2),(3,f3)]:
    pts=(R.ideal([F,f])).variety(QQbar) if False else None
    J=R.ideal([F,f]); print(k, J.radical().gens(), (k*T).xy(), 'deg', J.vector_space_dimension())
