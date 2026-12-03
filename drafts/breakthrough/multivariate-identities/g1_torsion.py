"""G1 framework (genus-1 special curves), torsion configurations.
E_t : y^2 + (1-c)xy - by = x^3 - bx^2 (Kubert/Tate family with T=(0,0) of order N, rational parameter t).
Terms = sections of one line bundle of degree delta with divisors D_i = sum m_k (kT), every m_k = 0 or >= 5,
all D_i with the same group sum s.  Via h = f*(x - x(sT)) (if s != 0) all sections are elements of L(nO),
n = delta (+1), vanishing on D_i (+ (-sT)).  We look for parameters t where four of them are linearly dependent.
Work over GF(p) for every t in GF(p); report t values; candidates matching a small rational in several primes
are re-checked exactly.  usage: g1_torsion.py N deltamax p1 [p2 ...]"""
import sys, itertools
N = int(sys.argv[1]); DMAXd = int(sys.argv[2]); PRIMES = [int(a) for a in sys.argv[3:]]

def kubert(N, t, inv):
    """(b, c) as functions of t over GF(p) (inv = modular inverse); None if undefined"""
    try:
        if N == 5: return t, t
        if N == 6: return t + t*t, t
        if N == 7: return t**3 - t*t, t*t - t
        if N == 8: return (2*t-1)*(t-1), (2*t-1)*(t-1)*inv(t)
        if N == 9: c = t*t*(t-1); return c*(t*t-t+1), c
        if N == 10:
            q = t*t - 3*t + 1; iq = inv(q)
            return t**3*(t-1)*(2*t-1)*iq*iq, -t*(t-1)*(2*t-1)*iq
        if N == 12:
            im = inv(t-1)
            return t*(2*t-1)*(2*t*t-2*t+1)*(3*t*t-3*t+1)*im**4, -t*(2*t-1)*(3*t*t-3*t+1)*im**3
    except ZeroDivisionError:
        return None

class Ser:
    """truncated power series mod p"""
    def __init__(s, c, p, n): s.c = (list(c) + [0]*n)[:n]; s.p = p; s.n = n
    def __add__(s, o): o = o if isinstance(o, Ser) else Ser([o], s.p, s.n); return Ser([(a+b) % s.p for a, b in zip(s.c, o.c)], s.p, s.n)
    __radd__ = __add__
    def __neg__(s): return Ser([(-a) % s.p for a in s.c], s.p, s.n)
    def __sub__(s, o): return s + (-o if isinstance(o, Ser) else Ser([(-o) % s.p], s.p, s.n))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        if not isinstance(o, Ser): return Ser([a*o % s.p for a in s.c], s.p, s.n)
        r = [0]*s.n
        for i, a in enumerate(s.c):
            if a:
                for j in range(s.n - i): r[i+j] += a*o.c[j]
        return Ser([x % s.p for x in r], s.p, s.n)
    __rmul__ = __mul__

def run(p):
    inv = lambda a: pow(a % p, p - 2, p) if a % p else (_ for _ in ()).throw(ZeroDivisionError())
    hits = {}
    for t in range(2, p):
        bc = kubert(N, t, inv)
        if bc is None: continue
        b, c = bc[0] % p, bc[1] % p
        a1, a3, a2 = (1 - c) % p, (-b) % p, (-b) % p
        F = lambda X, Y: Y*Y + a1*X*Y + a3*Y - X*X*X - a2*X*X
        # discriminant check via b5 formula: just ensure the N points are distinct and nonsingular
        T = (0, 0)
        def add(P, Q):
            if P is None: return Q
            if Q is None: return P
            (x1, y1), (x2, y2) = P, Q
            if x1 == x2 and (y1 + y2 + a1*x2 + a3) % p == 0: return None
            if x1 == x2: lam = (3*x1*x1 + 2*a2*x1 - a1*y1) * inv(2*y1 + a1*x1 + a3) % p
            else: lam = (y2 - y1) * inv(x2 - x1) % p
            x3 = (lam*lam + a1*lam - a2 - x1 - x2) % p
            y3 = (-(lam + a1)*x3 - (y1 - lam*x1) - a3) % p
            return (x3, y3)
        try:
            pts = [None]; P = None
            for k in range(1, N + 1):
                P = add(P, T); pts.append(P)
        except ZeroDivisionError:
            continue
        if pts[N] is not None or any(pts[k] is None for k in range(1, N)): continue
        if len(set(pts[1:N])) != N - 1: continue
        # singular?  check partial derivatives at the points (cheap proxy) -- skip if any point is singular
        sing = False
        for (x0, y0) in pts[1:N]:
            Fy = (2*y0 + a1*x0 + a3) % p; Fx = (a1*y0 - 3*x0*x0 - 2*a2*x0) % p
            if Fy == 0 and Fx == 0: sing = True
        if sing: continue
        cache = {}
        def local(k, n):
            """series (X, Y) at kT in a local parameter, precision n"""
            if (k, n) in cache: return cache[(k, n)]
            x0, y0 = pts[k]
            Fy = (2*y0 + a1*x0 + a3) % p; Fx = (a1*y0 - 3*x0*x0 - 2*a2*x0) % p
            if Fy:
                X = Ser([x0, 1], p, n); Y = Ser([y0], p, n); iF = inv(Fy)
                for _ in range(n + 1): Y = Y - F(X, Y) * iF
            else:
                Y = Ser([y0, 1], p, n); X = Ser([x0], p, n); iF = inv(Fx)
                for _ in range(n + 1): X = X + F(X, Y) * iF
            cache[(k, n)] = (X, Y); return X, Y
        res = []
        for delta in range(5, DMAXd + 1):
            # divisors: multiplicities >= 5 on points 0..N-1 (0 = O)
            divs = []
            for npts in range(1, delta // 5 + 1):
                for sup in itertools.combinations(range(N), npts):
                    for ms in itertools.product(range(5, delta + 1), repeat=npts):
                        if sum(ms) == delta: divs.append(tuple(zip(sup, ms)))
            bysum = {}
            for D in divs: bysum.setdefault(sum(k*m for k, m in D) % N, []).append(D)
            for s, Ds in bysum.items():
                if len(Ds) < 4: continue
                n = delta + (1 if s else 0)
                mons = [(i, j) for j in (0, 1) for i in range(n) if 2*i + 3*j <= n]
                assert len(mons) == n
                vecs = []
                for D in Ds:
                    E = dict(D)
                    if s: E[(-s) % N] = E.get((-s) % N, 0) + 1
                    rows = []; allowed = [mn for mn in mons if 2*mn[0] + 3*mn[1] <= n - E.get(0, 0)]
                    for k, m in E.items():
                        if k == 0: continue
                        X, Y = local(k, m)
                        pw = {}
                        for (i, j) in allowed:
                            f = Ser([1], p, m)
                            for _ in range(i): f = f * X
                            if j: f = f * Y
                            pw[(i, j)] = f.c
                        for o in range(m): rows.append([pw[mn][o] for mn in allowed])
                    # kernel of rows (mod p) -> should be 1-dim
                    ker = kernel_mod(rows, len(allowed), p)
                    if len(ker) != 1: vecs = None; break
                    v = dict(zip(allowed, ker[0])); vecs.append([v.get(mn, 0) for mn in mons])
                if vecs is None: continue
                for q in itertools.combinations(range(len(Ds)), 4):
                    if rank_mod([vecs[i] for i in q], p) < 4:
                        res.append((delta, s, tuple(Ds[i] for i in q)))
        if res: hits[t] = res
    return hits

def rref(M, ncols, p):
    M = [r[:] for r in M]; piv = []; r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]; iv = pow(M[r][c], p - 2, p)
        M[r] = [x*iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(a - f*b) % p for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv
def rank_mod(M, p): return len(rref(M, len(M[0]), p)[1])
def kernel_mod(M, ncols, p):
    R_, piv = rref(M, ncols, p) if M else ([], [])
    free = [c for c in range(ncols) if c not in piv]; out = []
    for f in free:
        v = [0]*ncols; v[f] = 1
        for row, c in zip(R_, piv): v[c] = (-row[f]) % p
        out.append(v)
    return out

if __name__ == '__main__':
    for p in PRIMES:
        h = run(p)
        print(f'N={N} p={p}: {len(h)} parameter values with a dependency', flush=True)
        for t, res in sorted(h.items()):
            # small rational reconstruction of t
            cands = [(u, v) for v in range(1, 30) for u in range(-60, 61) if (u - v*t) % p == 0]
            print('  t =', t, 'small rationals:', cands[:3], 'hits:', len(res), res[:3], flush=True)
