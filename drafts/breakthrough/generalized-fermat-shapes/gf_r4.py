"""r = 4 by kernel triples, NO size bound:  A x^4 + B y^4 = C z^4  (genus-3 diagonal quartic).

Every coprime r=4 solution a + b = c is uniquely a = A x^4, b = B y^4, c = C z^4 with A, B, C fourth-power-free, pairwise
coprime, x, y, z pairwise coprime, gcd(x, BC) = gcd(y, AC) = gcd(z, AB) = 1 and rad(A) | x, rad(B) | y, rad(C) | z
(4-powerful <=> every prime with exponent not divisible by 4 also divides the 4th-power part). Conversely any such
positive (x, y, z) is an r = 4 solution.  The kernel triple (A, B, C) is decided ("no solution, any size") by:

 L  local obstruction: no Z_p-point with the radical/coprimality constraints for some p | 2ABC or p < 37
    (exact: mod p for odd p, mod 32 for p = 2, Hensel on a unit variable with unit coefficient; p >= 37, p !| 2ABC
    always has points by Weil, so only these p can obstruct);
 E  one of the three elliptic quotients (send one of x^4, y^4, z^4 to a square):
       k1 = DC^2 A B,  k2 = -DB^2 A C,  k3 = -DA^2 B C  (DX = squarefree part of X),  E_k : Y^2 = X^3 + k X,
    has rank 0, kk = k mod 4th powers != 4: a point with xyz != 0 maps to (X, Y) = (al u^2, al u v), X, Y != 0, a
    non-2-torsion point, and torsion of E_k is Z/2 or Z/2 x Z/2 unless kk = 4 (Z/4).  Rank 0 is proved by 2-descent
    (ellrank upper bound 0), or by analytic rank 0 (L(E,1) != 0 numerically; Kolyvagin) -- flagged 'E_an'.
Anything else is 'open' (all three quotients of positive rank, or rank undetermined).

usage: gf_r4.py N OUT.jsonl     (A <= B and C, all <= N)"""
import sys, json, math
import cypari2
pari = cypari2.Pari(); pari.allocatemem(300 * 10**6)

SMALL = [int(p) for p in pari.primes(11)]  # primes < 37


def fpf(n):
    return n == 1 or all(int(e) < 4 for e in pari.factor(n)[1])


def core(n):
    return int(pari.core(n))


def primes_of(n):
    return [int(p) for p in pari.factor(n)[0]] if abs(n) > 1 else []


def fourth_free(k):
    s = 1
    for p, e in zip(*pari.factor(abs(k))):
        s *= int(p) ** (int(e) // 4)
    return k // s ** 4


POW = {}


def fourth_vals(p):
    """[(x^4 mod M, p | x)] over x mod M, deduplicated; M = p or 32"""
    if p not in POW:
        M = 32 if p == 2 else p
        POW[p] = (M, sorted({(pow(x, 4, M), x % p == 0) for x in range(M)}))
    return POW[p]


def local_ok(coef, p):
    """exists x, y, z in Z_p, at most one divisible by p, p | coef_i => p | var_i, sum coef_i var_i^4 = 0 (coef = (A, B, -C))"""
    M, V = fourth_vals(p)
    for i in range(3):  # normalise var i to 1 (it is a unit with unit coefficient)
        if coef[i] % p == 0: continue
        j, k = [t for t in range(3) if t != i]
        for vj, dj in V:
            if (coef[j] % p == 0) and not dj: continue
            for vk, dk in V:
                if dj and dk: continue
                if (coef[k] % p == 0) and not dk: continue
                if (coef[i] + coef[j] * vj + coef[k] * vk) % M == 0: return True
    return False


CUR = {}


def rank0(kk):
    """'E' proved rank 0 by descent, 'E_an' by analytic rank 0, None otherwise; cached on kk"""
    if kk in CUR: return CUR[kk]
    E = pari.ellinit([0, 0, 0, kk, 0])
    rl, ru = [int(t) for t in pari.ellrank(E)[:2]]
    res = None
    if ru == 0: res = 'E'
    elif rl == 0:
        try:
            ar = pari.ellanalyticrank(E)
            if int(ar[0]) == 0 and abs(float(ar[1])) > 1e-6: res = 'E_an'
        except cypari2.PariError:
            pass  # shortcut: conductor too large for the stack -> undecided
    CUR[kk] = (res, rl, ru)
    return CUR[kk]


def decide(A, B, C):
    rec = dict(A=A, B=B, C=C)
    for p in sorted(set(SMALL) | set(primes_of(2 * A * B * C))):
        if not local_ok((A, B, -C), p):
            rec['st'] = 'L'; rec['p'] = p; return rec
    ks = [core(C) ** 2 * A * B, -core(B) ** 2 * A * C, -core(A) ** 2 * B * C]
    rec['ranks'] = []
    for i, k in enumerate(ks):
        kk = fourth_free(k)
        res, rl, ru = rank0(kk)
        rec['ranks'].append([rl, ru])
        if res and kk != 4:
            rec['st'] = res; rec['q'] = i + 1; return rec
    rec['st'] = 'open'; return rec


def main():
    N, out = int(sys.argv[1]), sys.argv[2]
    done = set()
    try:
        for l in open(out):
            j = json.loads(l); done.add((j['A'], j['B'], j['C']))
    except FileNotFoundError:
        pass
    F = [a for a in range(1, N + 1) if fpf(a)]
    with open(out, 'a') as f:
        for A in F:
            for B in F:
                if B < A or math.gcd(A, B) != 1 or (A == B != 1): continue
                for C in F:
                    if math.gcd(C, A * B) != 1 or (A, B, C) in done: continue
                    f.write(json.dumps(decide(A, B, C)) + '\n'); f.flush()


if __name__ == '__main__':
    main()
