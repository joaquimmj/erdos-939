"""Refined Pluecker filter for four-term identities sum T_i = 0 spanning a net (rank 3) of degree d on P^1.
At each point P the four orders mu_i (min 0, no common root) are orders of elements of a 3-dim linear system, whose
vanishing sequence v0=0 < v1 < v2 has exactly 3 elements and contains every mu_i; ord_P W = (v1-1)+(v2-2) and
sum_P ord_P W = 3d - 6 (Pluecker, genus 0).  [proved, standard]
Lower bound wmin(P):
  - >3 distinct orders: impossible.  3 distinct orders D: sequence = D (exact); if the largest value is repeated, a
    combination of the two terms has larger order, not in D: impossible (terms not proportional).
  - 2 distinct {0,v}: if v repeated -> (0,v,>v): 2v-2; else (0,v1,v) or (0,v,v2): >= v-2 (>= 0).
  - all 0: 0.
Also every lower bound of o3_identities (sum_i max(0, mu_i-2)) holds; we take the max."""
def wmin(mu):
    D = sorted(set(mu))
    o3 = sum(max(0, m - 2) for m in mu)
    if len(D) > 3: return None
    if len(D) == 3:
        if mu.count(D[2]) > 1: return None
        w = (D[1] - 1) + (D[2] - 2)
        return None if o3 > w else w
    if len(D) == 2:
        v = D[1]
        return max(o3, 2*v - 2 if mu.count(v) > 1 else max(0, v - 2))
    return 0
def ok(st, pat, d):
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    pts = [A, B]
    L = 1 + max((x for t in st for x in t), default=-1)
    for x in range(L):
        pts.append([dict(zip(st[i], pat[i][1])).get(x, 0) for i in range(4)])
    tot = 0
    for mu in pts:
        w = wmin(mu)
        if w is None: return False
        tot += w
    return tot <= 3*d - 6
if __name__ == '__main__':
    import sys, ast
    # self-check on the known identities: Price r=6 is 5 terms (skip); sqrt5 K=4 identity (o3_identities):
    # 5s5 Y[(X+Y)^5+(X-Y)^5] = X[(X+s5 Y)^5-(X-s5Y)^5], t = X/Y: terms t^0 (t+1)^5 s^1, (t-1)^5 s, t (t+s5)^5, t (t-s5)^5, d=6
    assert ok(((0,), (1,), (2,), (3,)), ((0, (5,)), (0, (5,)), (1, (5,)), (1, (5,))), 6)
    # conic identity d=10 all a=b=0, two roots per term
    assert ok(((0,1),(2,3),(4,5),(6,7)), tuple((0,(5,5)) for _ in range(4)), 10)
    n = k = 0
    out = open(sys.argv[2], 'w')
    for l in open(sys.argv[1]):
        if l.startswith('#'): continue
        name, st, pat, d, ex, K, L = l.strip().split('|')
        st, pat, d = ast.literal_eval(st), ast.literal_eval(pat), int(d)
        n += 1
        if ok(st, pat, d): k += 1; out.write(l)
    print(n, k)
