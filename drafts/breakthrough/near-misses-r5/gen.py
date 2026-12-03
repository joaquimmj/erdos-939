"""Write P (5-powerful >1, <= X) and Q (k*f, k 5-free in 2..K i.e. all exponents <=4, f in P u {1}, gcd(f,k)=1, kf<=X) as text."""
import sys; sys.path.insert(0, '/home/user/erdos-939/search')
from math import gcd
from rpow import rpowerful
X, K = int(float(sys.argv[1])), int(sys.argv[2])
P = rpowerful(5, X)
def fivefree(k):
    p = 2
    while p * p <= k:
        e = 0
        while k % p == 0: k //= p; e += 1
        if e >= 5: return False
        p += 1
    return True
ks = [k for k in range(1, K + 1) if fivefree(k)]
Q = sorted((k * f, k) for k in ks for f in P if k * f <= X and gcd(f, k) == 1)
open('P.txt', 'w').write('\n'.join(map(str, P[1:])) + '\n')
open('Q.txt', 'w').write('\n'.join(f'{q} {k}' for q, k in Q) + '\n')
print(len(P) - 1, len(Q))
