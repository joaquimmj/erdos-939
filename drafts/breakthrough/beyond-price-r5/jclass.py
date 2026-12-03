"""Classify the mod-p hits of scan_full.log by j-invariant: are they reductions of the two known Q-identities
(Z/6, d=6, conductor 30, Kubert t=-1/4) and (Z/4, d=8, conductor 56, b=-1/2) or of the golden one (j=-25/2)?"""
import re
from sage.all import GF, QQ, EllipticCurve
t = QQ(-1)/4; j6 = EllipticCurve([1 - t, -(t + t*t), -(t + t*t), 0, 0]).j_invariant()
b = QQ(-1)/2; j4 = EllipticCurve([1, -b, -b, 0, 0]).j_invariant(); jg = QQ(-25)/2
print('j(Z6 identity) =', j6, ' j(Z4 identity) =', j4)
def kub(M, t, F):
    if M == 4: b, c = t, 0
    elif M == 5: b, c = t, t
    elif M == 6: b, c = t + t*t, t
    elif M == 8: b, c = (2*t-1)*(t-1), (2*t-1)*(t-1)/t
    elif M == 12: b, c = t*(2*t-1)*(2*t*t-2*t+1)*(3*t*t-3*t+1)/(t-1)**4, -t*(2*t-1)*(3*t*t-3*t+1)/(t-1)**3
    return EllipticCurve(F, [1 - c, -b, -b, 0, 0]).j_invariant()
cur = None; bad = 0
for line in open('scan_full.log'):
    m = re.match(r'(Z/2 x )?Z/(\d+)\s+p=(\d+)', line)
    if m: cyc = m.group(1) is None; M = int(m.group(2)); p = int(m.group(3)); F = GF(p); continue
    m = re.match(r'\s+t = (\d+)', line)
    if not m: continue
    tt = F(int(m.group(1)))
    if cyc: j = kub(M, tt, F)
    elif M == 2: j = EllipticCurve(F, [0, -(1 + tt), 0, tt, 0]).j_invariant()
    else: j = kub({4: 4, 6: 6, 8: 8}[M], tt, F)
    lab = [n for n, jj in (('Z6-id', j6), ('Z4-id', j4), ('golden', jg)) if F(jj) == j]
    if not lab: bad += 1
    print(('Z/%d' % M if cyc else 'Z/2xZ/%d' % M), p, int(tt), 'j =', j, '->', lab or 'UNEXPLAINED')
print('unexplained hits:', bad)
