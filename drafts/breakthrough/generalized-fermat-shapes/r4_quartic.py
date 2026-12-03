"""r = 4 via the genus-1 quartics  A x^4 + B y^4 = D w^2.

Every coprime r=4 solution a + b = c is uniquely  a = A x^4, b = B y^4, c = D w^2  with A, B fourth-power-free,
D squarefree, gcd(x, y) = 1, rad(A) | x, rad(B) | y, w powerful and D | w  (these are exactly "a, b, c 4-powerful").
(x : y : w) is a rational point of C_{A,B,D}.  With u = x/y, v = D w / y^2:  v^2 = alpha u^4 + beta, alpha = DA,
beta = DB, and (X, Y) = (alpha u^2, alpha u v) maps C onto the points of E_k : Y^2 = X^3 + k X, k = alpha beta,
whose X lies in the square class of alpha.  delta(P) = X(P) mod squares is a homomorphism E(Q) -> Q*/Q*^2, so the
points of C are the coset delta^{-1}(alpha) (exactly, given a full Mordell-Weil basis).

usage: r4_quartic.py NA ND HCAP OUT.jsonl     (A, B <= NA fourth-power-free coprime, D <= ND squarefree)
Output: one json line per triple with status
   empty   : alpha not in delta(E(Q))  -> C(Q) = {} (proved when rank_proved and saturated)
   finite  : rank 0, all points checked -> no solution in this class (proved when rank_proved)
   search  : rank >= 1, every point of C with canonical height <= HCAP checked
and any hit (printed loudly, to be checked with search/verify.py)."""
import sys, json, math
import cypari2
pari = cypari2.Pari(); pari.allocatemem(400 * 10**6)
from sage.all import EllipticCurve, QQ

SMALLP = [int(p) for p in pari.primes(1229)]  # primes < 10^4


def fpf(n):  # fourth-power-free?
    return all(e < 4 for e in pari.factor(n)[1]) if n > 1 else True


def sqf(n):
    return bool(pari.issquarefree(n))


def core(q):  # squarefree class of a nonzero rational
    q = QQ(q); return int(pari.core(int(q.numerator()) * int(q.denominator())))


def rad_primes(n):
    return [int(p) for p in pari.factor(n)[0]] if n > 1 else []


def fourth_free(k):  # k = kk * s^4
    s = 1
    for p, e in zip(*pari.factor(k)):
        s *= int(p) ** (int(e) // 4)
    return k // s ** 4, s


PRIMORIAL = int(pari('prod(i=1,primepi(2*10^6),prime(i))'))  # primes < 2e6


def powerful(w):
    """1 powerful, 0 not, None undecided (huge cofactor with no prime factor < 2e6 and not a perfect power)"""
    w = abs(w)
    if w == 1: return 1
    g = math.gcd(w, PRIMORIAL % w)
    for p in rad_primes(g):
        e = 0
        while w % p == 0: w //= p; e += 1
        if e == 1: return 0
    if w == 1: return 1
    if w < 4 * 10**12: return 0  # a single prime > 2e6, or product of such to the first power
    if len(str(w)) <= 70: return int(pari.ispowerful(w))
    if pari.ispower(w): return int(pari.ispowerful(w))
    return None


CURVES = {}


def curve(kk):
    if kk in CURVES: return CURVES[kk]
    E = pari.ellinit([0, 0, 0, kk, 0])
    rl, ru, _, pts = pari.ellrank(E, 2)
    rl, ru = int(rl), int(ru)
    tors = [list(map(QQ, t)) for t in pari.elltors(E)[2]]
    # torsion group: enumerate all torsion points via generators (cyclic here: Z/2 or Z/4)
    T = [None]
    if tors:
        g = tors[0]; Es = EllipticCurve(QQ, [kk, 0]); G = Es(g); P = G
        while not P.is_zero(): T.append(P); P = P + G
    Es = EllipticCurve(QQ, [kk, 0])
    gens, sat = [], True
    if rl >= 1:
        pts = [Es(list(map(QQ, p))) for p in pts]
        try:
            gens, idx, reg = Es.saturation(pts)  # rigorous full saturation (max_prime=-1)
        except Exception:
            gens, sat = pts, False
        gens = Es.lll_reduce(gens)[0] if len(gens) > 1 else gens
    H = Es.height_pairing_matrix(gens) if gens else None
    d = dict(E=Es, rl=rl, ru=ru, gens=gens, T=[t for t in T], sat=sat, H=H)
    CURVES[kk] = d; return d


def dclass(P, kk):
    if P is None or P.is_zero(): return 1
    return core(kk) if P[0] == 0 else core(P[0])


def mulclass(a, b):
    return int(pari.core(a * b))


def check_point(A, B, D, alpha, beta, s, P, stats):
    """P on E_kk; map to E_k (k = kk s^4): X = s^2 X'."""
    X, Y = P[0] * s ** 2, P[1] * s ** 3
    if X == 0: return None
    u2 = X / alpha
    if not u2.is_square(): raise AssertionError('class mismatch')
    u = abs(u2.sqrt()); x, y = int(u.numerator()), int(u.denominator())
    v = Y / (alpha * u)
    assert v ** 2 == alpha * u ** 4 + beta
    w = v * y ** 2 / D
    assert w.is_integer(); w = abs(int(w))
    assert A * x ** 4 + B * y ** 4 == D * w ** 2
    stats['pts'] += 1
    stats.setdefault('xy', set()).add((x, y))
    if any(x % p for p in rad_primes(A)) or any(y % p for p in rad_primes(B)): return None
    if math.gcd(x, B) != 1 or math.gcd(y, A) != 1: return None
    stats['c1'] += 1
    if w % D: return None
    stats['c2'] += 1
    pw = powerful(w)
    if pw is None:
        stats['undecided'] += 1; stats.setdefault('und', []).append(len(str(w))); return None
    if pw:
        print('HIT', A, B, D, x, y, w, flush=True)
        return (x, y, w)
    return None


def triple(A, B, D, HCAP):
    alpha, beta = D * A, D * B
    k = alpha * beta; kk, s = fourth_free(k)
    C = curve(kk)
    target = core(alpha)
    rec = dict(A=A, B=B, D=D, kk=kk, rl=C['rl'], ru=C['ru'], sat=C['sat'])
    rec['rank_proved'] = C['rl'] == C['ru']
    stats = dict(pts=0, c1=0, c2=0, undecided=0); hits = []
    gcls = [dclass(G, kk) for G in C['gens']]
    tcls = [dclass(t, kk) for t in C['T']]
    # image of delta: span of gcls and tcls
    img = {1}
    for c in gcls + tcls:
        img |= {mulclass(c, z) for z in img}
    if target not in img:
        rec['status'] = 'empty'; return rec, hits
    r = len(C['gens'])
    if r == 0:
        for t, tc in zip(C['T'], tcls):
            if tc == target and t is not None:
                h = check_point(A, B, D, alpha, beta, s, t, stats)
                if h: hits.append(h)
        rec['status'] = 'finite' if C['rl'] == 0 else 'gens_missing'
    else:
        Hm = pari.matrix(r, r, [float(C['H'][i, j]) for i in range(r) for j in range(r)])
        vecs = pari.qfminim(Hm, HCAP, 200000, 2)
        vl = [[0] * r] + [[int(c) for c in vecs[2][j]] for j in range(len(vecs[2]))]
        nvec = 0
        for n in vl:
            cn = 1
            for ni, ci in zip(n, gcls):
                if ni % 2: cn = mulclass(cn, ci)
            for t, tc in zip(C['T'], tcls):
                if mulclass(cn, tc) != target: continue
                P = sum((ni * G for ni, G in zip(n, C['gens'])), C['E'](0))
                if t is not None: P = P + t
                if P.is_zero(): continue
                nvec += 1
                h = check_point(A, B, D, alpha, beta, s, P, stats)
                if h: hits.append(h)
        rec['status'] = 'search'; rec['nvec'] = nvec; rec['hcap'] = HCAP
        rec['qfminim_complete'] = len(vecs[2]) < 200000
    rec.update({k_: v_ for k_, v_ in stats.items() if k_ not in ('und', 'xy')})
    rec['_xy'] = stats.get('xy', set())
    if 'und' in stats: rec['und_digits_max'] = max(stats['und'])
    return rec, hits


def main():
    NA, ND, HCAP, out = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    done = set()
    try:
        for l in open(out):
            j = json.loads(l); done.add((j['A'], j['B'], j['D']))
    except FileNotFoundError:
        pass
    f = open(out, 'a')
    As = [a for a in range(1, NA + 1) if fpf(a)]
    Ds = [d for d in range(1, ND + 1) if sqf(d)]
    for A in As:
        for B in As:
            if B < A or math.gcd(A, B) != 1 or (A == B and A != 1): continue
            for D in Ds:
                if math.gcd(D, A * B) != 1 or (A, B, D) in done: continue
                rec, hits = triple(A, B, D, HCAP)
                if hits: rec['hits'] = [list(map(str, h)) for h in hits]
                rec.pop('_xy')
                f.write(json.dumps(rec) + '\n'); f.flush()


if __name__ == '__main__':
    main()
