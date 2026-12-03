from sage.all import *
for tv in [2,3]:
    t=QQ(tv); c=t**2*(t-1); b=c*(t**2-t+1)
    E=EllipticCurve([1-c,-b,-b,0,0]); T=E(0,0); print(tv, T.order())
