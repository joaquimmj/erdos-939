"""Riemann-Hurwitz test for the six projections h_ij = T_i/T_j (projection of the plane curve from L_i cap L_j).
D = d - deg gcd(T_i, T_j);  2D - 2 >= sum over P of (e_P - 1) restricted to the fibres h = 0, infinity, -1:
  o_i != o_j at P : e_P = |o_i - o_j|
  o_i == o_j = m  : h(P) = -1 iff ord(T_i + T_j) > m; ord(T_i+T_j) = ord(T_k+T_l) >= q_lb, q_lb = min(o_k,o_l)
                    (exact if o_k != o_l), so e_P >= q_lb - m when q_lb > m.
Valid when the four terms are pairwise independent (always, see notes)."""
import sys; sys.path.insert(0, '.')

def points(st, pat, d):
    A = [a for a, _ in pat]; B = [d - a - sum(es) for a, es in pat]
    pts = [tuple(A), tuple(B)]
    for x in sorted(set(x for t in st for x in t)):
        pts.append(tuple(dict(zip(st[i], pat[i][1])).get(x, 0) for i in range(4)))
    return pts

def rh_slack(st, pat, d):
    """min over the 6 pairs of (2D - 2 - lower bound of ramification); negative => impossible"""
    pts = points(st, pat, d); worst = None
    for i in range(4):
        for j in range(i+1, 4):
            k, l = [x for x in range(4) if x not in (i, j)]
            D = d - sum(min(o[i], o[j]) for o in pts); ram = 0
            for o in pts:
                if o[i] != o[j]: ram += abs(o[i] - o[j]) - 1
                else:
                    m = o[i]; q = min(o[k], o[l])
                    if q > m: ram += q - m - 1
            s = 2*D - 2 - ram
            worst = s if worst is None else min(worst, s)
    return worst

if __name__ == '__main__':
    st = ((0,), (1,), (2,), (3,)); pat = ((0, (5,)), (0, (5,)), (1, (5,)), (1, (5,)))
    print('sqrt5 rh slack', rh_slack(st, pat, 6))
    for n in (2, 3):
        stn = tuple(tuple(range(i*n, (i+1)*n)) for i in range(4))
        patn = ((0, (5,)*n), (0, (5,)*n), (n, (5,)*n), (n, (5,)*n))
        print('sqrt5 o t^%d rh slack' % n, rh_slack(stn, patn, 6*n))
    print('cube', rh_slack(((0,), (1,), (), ()), ((0, (3,)), (0, (3,)), (2, ()), (0, ())), 3))
