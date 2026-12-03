"""G1, single contact, NON-CYCLIC rational torsion Z/2 x Z/2N (N = 1..4), degrees d = 6..12 (d even).
Identity  l1 + l2 f_{T2} + l3 f_{T3} + l4 f_{T4} = 0 on E, div f_T = d(T) - d(O), {O,T2,T3,T4} in E(Q)_tors.
(For d <= 9 single contact is forced; Galois-fixed contact points => T_i in E(Q)_tors; cyclic groups were scanned by
drafts/breakthrough/multivariate-identities/g1_torsion.py; this file adds Z/2 x Z/2N.)
Method: over F_p, Kubert curve with T of order 2N (N = 2,3,4; Legendre y^2 = x(x-1)(x-l) for N = 1), keep parameters
where the full 2-torsion is F_p-rational, G = <T> + E[2]; every 4-subset {O, ...} whose differences are killed by d.
pure python (fast).  usage: g1_cc.py p [Nlist]"""
import sys, itertools, os
CONTROL = os.environ.get('CONTROL') == '1'  # cyclic mode: Z/N (Kubert), N = argument; no 2-torsion requirement

class Ser:
    def __init__(s, c, p, n): s.c = (list(c) + [0]*n)[:n]; s.p = p; s.n = n
    def __add__(s, o):
        o = o if isinstance(o, Ser) else Ser([o], s.p, s.n); return Ser([(a+b) % s.p for a, b in zip(s.c, o.c)], s.p, s.n)
    __radd__ = __add__
    def __neg__(s): return Ser([(-a) % s.p for a in s.c], s.p, s.n)
    def __sub__(s, o): return s + (-o if isinstance(o, Ser) else Ser([(-o) % s.p], s.p, s.n))
    def __mul__(s, o):
        if not isinstance(o, Ser): return Ser([a*o % s.p for a in s.c], s.p, s.n)
        r = [0]*s.n
        for i, a in enumerate(s.c):
            if a:
                for j in range(s.n - i): r[i+j] += a*o.c[j]
        return Ser([x % s.p for x in r], s.p, s.n)
    __rmul__ = __mul__

def rref(M, ncols, p):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]; iv = pow(M[r][c], p - 2, p); M[r] = [x*iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f*b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv
def kernel_mod(M, ncols, p):
    R_, piv = rref(M, ncols, p); free = [c for c in range(ncols) if c not in piv]; out = []
    for f in free:
        v = [0]*ncols; v[f] = 1
        for row, c in zip(R_, piv): v[c] = (-row[f]) % p
        out.append(v)
    return out

def curve(N, t, p, inv):
    """long Weierstrass (a1,a2,a3,a4,a6) and a point T of order 2N (CONTROL: order M = N directly, Kubert)"""
    if CONTROL:
        M = N
        if M == 4: b, c = t, 0
        elif M == 5: b, c = t, t
        elif M == 6: b, c = t + t*t, t
        elif M == 7: b, c = t**3 - t*t, t*t - t
        elif M == 8: b, c = (2*t-1)*(t-1), (2*t-1)*(t-1)*inv(t)
        elif M == 9: c = t*t*(t-1); b = c*(t*t-t+1)
        elif M == 10:
            q = t*t - 3*t + 1; iq = inv(q); b, c = t**3*(t-1)*(2*t-1)*iq*iq, -t*(t-1)*(2*t-1)*iq
        elif M == 12:
            im = inv(t-1); b, c = t*(2*t-1)*(2*t*t-2*t+1)*(3*t*t-3*t+1)*im**4, -t*(2*t-1)*(3*t*t-3*t+1)*im**3
        return ((1 - c) % p, (-b) % p, (-b) % p, 0, 0), (0, 0)
    if N == 1: return (0, (-(1 + t)) % p, 0, t % p, 0), None
    if N == 2: b, c = t, 0
    elif N == 3: b, c = t + t*t, t
    elif N == 4: b, c = (2*t-1)*(t-1), (2*t-1)*(t-1)*inv(t)
    return ((1 - c) % p, (-b) % p, (-b) % p, 0, 0), (0, 0)

def run(p, N, DMAX=12):
    inv = lambda a: pow(a % p, p - 2, p) if a % p else (_ for _ in ()).throw(ZeroDivisionError())
    hits = []; ngood = 0
    for t in range(1, p):
        try: (a1, a2, a3, a4, a6), T = curve(N, t, p, inv)
        except ZeroDivisionError: continue
        b2 = (a1*a1 + 4*a2) % p; b4 = (2*a4 + a1*a3) % p; b6 = (a3*a3 + 4*a6) % p
        b8 = (a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4) % p
        disc = (-b2*b2*b8 - 8*b4**3 - 27*b6*b6 + 9*b2*b4*b6) % p
        if disc == 0: continue
        F = lambda X, Y: Y*Y + a1*X*Y + a3*Y - X*X*X - a2*X*X - a4*X - a6
        def add(P, Q):
            if P is None: return Q
            if Q is None: return P
            (x1, y1), (x2, y2) = P, Q
            if x1 == x2 and (y1 + y2 + a1*x2 + a3) % p == 0: return None
            if x1 == x2: lam = (3*x1*x1 + 2*a2*x1 + a4 - a1*y1) * inv(2*y1 + a1*x1 + a3) % p
            else: lam = (y2 - y1) * inv(x2 - x1) % p
            x3 = (lam*lam + a1*lam - a2 - x1 - x2) % p
            return (x3, (-(lam + a1)*x3 - (y1 - lam*x1) - a3) % p)
        # 2-torsion: 2y + a1 x + a3 = 0
        two = []
        for x in range(p):
            y = (-(a1*x + a3)) * inv(2) % p
            if F(x, y) % p == 0: two.append((x, y))
        if len(two) != 3 and not CONTROL: continue
        if CONTROL: two = []
        cyc = [None]
        if T is not None:
            P = None
            for k in range(N if CONTROL else 2*N): P = add(P, T); cyc.append(P)
            if cyc[-1] is not None: continue
            cyc = cyc[:-1]
        G = set()
        for A in cyc:
            for B in [None] + two: G.add(add(A, B))
        if len(G) != (N if CONTROL else 4*N): continue
        ngood += 1
        cache = {}
        def fvec(P, d):
            if (P, d) in cache: return cache[(P, d)]
            x0, y0 = P
            Fy = (2*y0 + a1*x0 + a3) % p; Fx = (a1*y0 - 3*x0*x0 - 2*a2*x0 - a4) % p
            if Fy:
                X = Ser([x0, 1], p, d); Y = Ser([y0], p, d); iF = inv(Fy)
                for _ in range(d + 1): Y = Y - F(X, Y) * iF
            else:
                Y = Ser([y0, 1], p, d); X = Ser([x0], p, d); iF = inv(Fx)
                for _ in range(d + 1): X = X - F(X, Y) * iF
            assert all(c == 0 for c in F(X, Y).c), 'local expansion failed'
            mons = [(i, j) for j in (0, 1) for i in range(d) if 2*i + 3*j <= d]
            cols = []
            for (i, j) in mons:
                f = Ser([1], p, d)
                for _ in range(i): f = f * X
                if j: f = f * Y
                cols.append(f.c)
            rows = [[cols[m][o] for m in range(len(mons))] for o in range(d)]
            ker = kernel_mod(rows, len(mons), p)
            cache[(P, d)] = ker[0] if len(ker) == 1 else None
            return cache[(P, d)]
        def order(P):
            k, Q = 1, P
            while Q is not None: Q = add(Q, P); k += 1
            return k
        nz = [P for P in G if P is not None]
        for sub in itertools.combinations(nz, 3):
            e = 1
            for P in sub:
                o = order(P); e = e*o // __import__('math').gcd(e, o)
            for d in range(5, DMAX + 1):
                if d % e: continue
                vs = [fvec(P, d) for P in sub]
                if any(v is None for v in vs): continue
                M = [[1] + [0]*(d - 1)] + vs
                if len(rref(M, d, p)[1]) < 4:
                    hits.append((t, d, tuple(order(P) for P in sub), noncyclic(sub, add)))
    return ngood, hits

def noncyclic(sub, add):
    return True  # reported only; cyclic subsets were covered elsewhere

if __name__ == '__main__':
    p = int(sys.argv[1]); Ns = [int(a) for a in sys.argv[2:]] or [1, 2, 3, 4]
    for N in Ns:
        ng, h = run(p, N)
        print(f'{"Z/%d" % N if CONTROL else "Z/2 x Z/%d" % (2*N)}  p={p}: {ng} parameter values with that rational torsion; dependent subsets: {len(h)}', flush=True)
        for x in h[:40]:
            t = x[0]; cands = [(u, v) for v in range(1, 40) for u in range(-80, 81) if (u - v*t) % p == 0]
            print('   t =', t, 'small rationals', cands[:3], 'd =', x[1], 'orders', x[2], flush=True)
