"""Sharp local Pluecker test for four-term Price-type relations (any R, any K).

Setting: sum_i l_i T_i = 0, T_i = t^a_i prod_j (t - rho_j)^e_ij, homogeneous degree d (b_i = d - deg T_i),
any three T_i independent, no common zero.  V = span(T_i) is a base-point-free g^2_d on P^1, so the Pluecker
formula gives EXACTLY   sum_{P in P^1} r(P) = 3d - 6,  r(P) = nu1 + (nu2 - 1) + (nu3 - 2),
nu1 < nu2 < nu3 the vanishing orders of V at P.  Lower bound for r(P) from the orders o_i of the T_i at P:
  (i)  every o_i is one of the nu_j (each nonzero element of V has order nu_1, nu_2 or nu_3);
  (ii) dim V_{>=o} = #{j : nu_j >= o} >= min(#{i : o_i >= o}, 3)  (any three T_i independent).
rmin(o) = min r over nu satisfying (i),(ii); +inf if none (e.g. a root in exactly 3 terms, or a unique minimum).
Necessary condition:  sum_P rmin(P) <= 3d - 6  (P over 0, infinity and the nonzero roots).
The repo bound d <= 2K - 6 + sum min(a,2) + sum min(b,2) is the weaker version with r(P) >= sum_i (o_i - 2)^+.
"""
import itertools, functools

@functools.lru_cache(maxsize=None)
def rmin(o):
    o = tuple(sorted(o)); top = max(o) + 4; best = None
    for nu in itertools.combinations(range(top + 1), 3):
        if any(x not in nu for x in o): continue
        if any(sum(n >= v for n in nu) < min(sum(x >= v for x in o), 3) for v in range(top + 1)): continue
        r = nu[0] + nu[1] - 1 + nu[2] - 2
        if best is None or r < best: best = r
    return best   # None = impossible

def excess(st, pat, d):
    """3d - 6 - sum rmin  (must be >= 0 for a relation to exist); None if some point is impossible."""
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    tot = 0
    for o in (A, B):
        r = rmin(tuple(o))
        if r is None: return None
        tot += r
    labels = sorted(set(x for t in st for x in t))
    for x in labels:
        o = [dict(zip(st[i], pat[i][1])).get(x, 0) for i in range(4)]
        r = rmin(tuple(o))
        if r is None: return None
        tot += r
    return 3*d - 6 - tot

if __name__ == '__main__':
    # self-checks: known identities must pass with excess >= 0
    # sqrt5 identity (K=4, d=6): Y(X+Y)^5, Y(X-Y)^5, X(X+s Y)^5, X(X-s Y)^5 ; in t = X/Y: a=(0,0,1,1), b=(1,1,0,0)
    st = ((0,), (1,), (2,), (3,)); pat = ((0, (5,)), (0, (5,)), (1, (5,)), (1, (5,)))
    print('sqrt5 excess', excess(st, pat, 6))
    # (t+1)^3 - (t-1)^3 = 6t^2 + 2 with R=3: terms (t+1)^3, (t-1)^3, t^2, 1 ; d=3
    print('cube excess', excess(((0,), (1,), (), ()), ((0, (3,)), (0, (3,)), (2, ()), (0, ())), 3))
    # Price r=5 style: (X+Y)^5 - (X-Y)^5 = 10X^4Y+20X^2Y^3+2Y^5 is 5 terms: not applicable.
    # composition t -> t^n of sqrt5: roots become n-th roots; each root single, mult 5; a=(0,0,n,n), b=(n,n,0,0), d=6n
    for n in (2, 3, 5):
        stn = tuple(tuple(range(i*n, (i+1)*n)) for i in range(4))
        patn = ((0, (5,)*n), (0, (5,)*n), (n, (5,)*n), (n, (5,)*n))
        print('sqrt5 o t^%d excess' % n, excess(stn, patn, 6*n))
    print('rmin examples', rmin((0, 0, 0, 5)), rmin((0, 0, 5, 5)), rmin((0, 0, 5, 7)), rmin((0, 5, 5, 5)), rmin((0, 0, 1, 2)), rmin((0, 0, 2, 2)))
