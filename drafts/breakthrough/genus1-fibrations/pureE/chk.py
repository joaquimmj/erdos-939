from sage.all import *
for name,b,c in [('n3 t=9', QQ(-1)/9+QQ(1)/81, QQ(-1)/9), ('n2 t=0', QQ(-1)/16, 0)]:
    print(name, 'disc', (EllipticCurve([1-c,-b,-b,0,0]).discriminant() if True else None))
