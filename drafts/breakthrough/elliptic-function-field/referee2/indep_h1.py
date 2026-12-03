# referee2: independent check of h=1 divisors and golden identity (eliminate y via norm)
from sage.all import QQ, NumberField, PolynomialRing, EllipticCurve
X_ = PolynomialRing(QQ,'X').gen(); K = NumberField(X_**2-X_-1,'phi'); b = K.gen()
R = PolynomialRing(K,['x','y']); x,y = R.gens()
a1,a3,a2 = 1-b,-b,-b
F = y**2+a1*x*y+a3*y-x**3-a2*x**2
rows = {1:[0,0,1,-1,1],2:[-b**3,-(b-3)*b**2,(b-1)*b,-2*b,1],3:[b**2,-b*(b+2),(b-1)*b,b+1,1],4:[-b,-2*b+1,1,-(b-2),1]}
xs = {1:0,2:b,3:b,4:0}
fs = {k: r[0]+r[1]*x+r[2]*y+r[3]*x**2+r[4]*x*y for k,r in rows.items()}
for k,f in fs.items():
    N = (f*f.subs(y=-y-a1*x-a3))
    # norm is symmetric in y,ybar => polynomial in x after eliminating y via resultant
    S = PolynomialRing(K,'X'); XX = S.gen()
    # exact: substitute y-sym: compute f*fbar mod F with y elimination by lex division
    Rl = PolynomialRing(K,['y','x'],order='lex'); yy,xx = Rl.gens()
    r = Rl(N).reduce([Rl(F)])
    print(k, 'norm in x only:', r.degree(yy)==0, S(r.subs({yy:0}).univariate_polynomial()(XX)).factor())
lam = {1:1,2:-1,3:-1,4:1}
s = sum(lam[k]*fs[k] for k in fs)
Rl = PolynomialRing(K,['y','x'],order='lex')
print('identity residue lex:', Rl(s).reduce([Rl(F)]))
E = EllipticCurve(K,[a1,a2,a3,0,0]); P = E(0,0); print('order P', P.order(), [ (k*P).xy() for k in range(1,5)])
