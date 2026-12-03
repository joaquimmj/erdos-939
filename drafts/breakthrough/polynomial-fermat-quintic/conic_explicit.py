from sage.all import *
x = polygen(QQ)
K = NumberField(4*x**4 - 2*x**2 + 1, 'b'); b = K.gen()
w = -2*b**2; assert w**2+w+1 == 0
d = -1/(2*b); a = -b-d; c = w; e = w**2; m3 = w**2; m4 = w
T = PolynomialRing(K, 't'); t = T.gen()
q2 = t**2+a*t+1; q3 = t**2+b*t+c; q4 = t**2+d*t+e
P = q2**5 + m3*q3**5 + m4*q4**5
print(P)
m1 = -P[5]
print('mu1 =', m1, ' check:', P + m1*t**5 == 0)
print('K =', K, 'disc', K.disc(), 'galois?', K.is_galois())
print('a,d =', a, d)
for f in (q2,q3,q4): print(f.factor())
