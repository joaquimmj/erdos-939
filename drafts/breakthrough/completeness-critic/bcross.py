# Cross-prime filter: rational Tate parameters b=u/v (|u|,|v|<=H) whose j(E_b) mod p lies in the set of
# nondegenerate h=2 hit j-values at every scanned prime. A genuine Q-identity on E_b must survive.
import sys
from math import gcd
hits = {23: {2, 7, 13, 10}, 31: {0, 11, 5, 8}, 41: {21, 6}, 61: {20, 4, 47, 56, 6}, 71: {21, 25, 65, 68}}
def jb(b, p):
    num = pow(b**4 - 12*b**3 + 14*b**2 + 12*b + 1, 3, p); den = (b**5 * (b*b - 11*b - 1)) % p
    return None if den == 0 else num * pow(den, -1, p) % p
H = int(sys.argv[1]) if len(sys.argv) > 1 else 200
out = []
for u in range(-H, H+1):
    for v in range(1, H+1):
        if gcd(u, v) != 1: continue
        ok = True
        for p, S in hits.items():
            if v % p == 0: ok = False; break
            if jb(u * pow(v, -1, p) % p, p) not in S: ok = False; break
        if ok: out.append((u, v))
print(len(out), "candidates of", "~", (2*H+1)*H*6//10, "; first:", out[:20])
small = sorted(out, key=lambda t: max(abs(t[0]), t[1]))[:15]
print("smallest-height survivors:", small)
