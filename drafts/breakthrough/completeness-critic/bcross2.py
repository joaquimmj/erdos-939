# b-level cross-prime filter. A rational b0 carrying a genuine non-symmetric h=2 identity must reduce, at every prime
# of good reduction where the scan was complete, into the hit b-set. p=23: zero hits, but some (E,T,P0) configurations
# were skipped, so allow every b whose j is a skipped curve's j (conservative).
import sys
from math import gcd
B = {31: {4, 8, 11, 12, 14, 18, 23, 27}, 41: {6, 11, 26, 34}, 61: {11, 17, 24, 33, 34, 42, 43, 45, 52},
     71: {8, 15, 36, 46, 52, 54, 62, 69}}
def jb(b, p):
    den = (b**5 * (b*b - 11*b - 1)) % p
    return None if den == 0 else pow(b**4 - 12*b**3 + 14*b**2 + 12*b + 1, 3, p) * pow(den, -1, p) % p
def ok(u, v):
    for p, S in B.items():
        if v % p == 0: return False   # conservative would be True; treat separately below
        b = u * pow(v, -1, p) % p
        if jb(b, p) is None: continue  # bad reduction: no constraint
        if b not in S: return False
    if v % 23: 
        b = u * pow(v, -1, 23) % 23
        if jb(b, 23) is not None and jb(b, 23) not in {2, 7, 13, 10}: return False
    return True
H = int(sys.argv[1]); out = [(u, v) for v in range(1, H+1) for u in range(-H, H+1) if gcd(u, v) == 1 and ok(u, v)]
print(len(out), sorted(out, key=lambda t: max(abs(t[0]), t[1]))[:20])
good = [t for t in out if all(jb(t[0] * pow(t[1], -1, p) % p, p) is not None for p in (23, 31, 41, 61, 71) if t[1] % p)]
print("good reduction at all five primes:", len(good), sorted(good, key=lambda t: max(abs(t[0]), t[1]))[:10])
bad = [t for t in out if t not in good]
print("bad somewhere, smallest:", sorted(bad, key=lambda t: max(abs(t[0]), t[1]))[:10])
