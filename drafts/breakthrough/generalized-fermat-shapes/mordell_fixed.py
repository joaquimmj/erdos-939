"""Signature (3,2) with fixed terms: ALL integer solutions, no size bound, of
        E z^3 - A x^2 = N        (A squarefree, E cubefree, A^3 E^2 N <= KMAX)
via integral points on Y^2 = X^3 + k, k = -A^3 E^2 N, X = A E z, Y = E A^2 x.
Every positive integer is uniquely A x^2 (A squarefree) and uniquely E z^3 (E cubefree), so for fixed N the union over
(A, E) is every pair (a, e) with e - a = N; we cover the shape box A^3 E^2 N <= KMAX completely.
  r = 4 : N = b0 (one fixed term),            solutions a + b0 = e with a, e 4-powerful, gcd(a, b0) = 1
  r = 5 : N = b0 + c0 (two fixed terms),      solutions a + b0 + c0 = e, all 5-powerful, joint gcd 1
Integral points: Sage integral_points with a Mordell-Weil basis from PARI ellrank (rank proved: rl == ru) saturated by
Sage (rigorous).  Curves where the rank is not proved or a timeout hits are recorded 'undecided'.
usage: mordell_fixed.py r FIXMAX KMAX OUT.jsonl"""
import sys, json, math, itertools
import cypari2
pari = cypari2.Pari(); pari.allocatemem(300 * 10**6)
from sage.all import EllipticCurve, QQ
from cysignals.alarm import alarm, cancel_alarm, AlarmInterrupt


def rpow(n, r):
    return n > 1 and all(int(e) >= r for e in pari.factor(n)[1])


def rpow_list(r, X):
    out = {1}
    for p in pari.primes(int(pari.primepi(int(X ** (1 / r)) + 1))):
        p = int(p); new = set()
        for m in out:
            q = m * p ** r
            while q <= X:
                new.add(q); q *= p
        out |= new
    return sorted(out - {1})


def points(k, TO=60):
    """sorted list of integral (X, Y), Y >= 0, on Y^2 = X^3 + k, or None if undecided"""
    E = EllipticCurve(QQ, [0, k])
    try:
        alarm(TO)
        rl, ru, _, pts = pari.ellrank(pari.ellinit([0, 0, 0, 0, k]), 2)
        if int(rl) != int(ru): cancel_alarm(); return None
        gens = []
        if int(rl):
            gens = E.saturation([E(list(map(QQ, p))) for p in pts])[0]
        P = E.integral_points(mw_base=gens, both_signs=False)
        cancel_alarm()
        return [(int(p[0]), abs(int(p[1]))) for p in P]
    except (AlarmInterrupt, RuntimeError, ValueError, ArithmeticError, cypari2.PariError):
        cancel_alarm(); return None


def main():
    r, FIX, KMAX, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    L = rpow_list(r, FIX)
    if r == 4: Ns = [(N, (N,)) for N in L]
    else: Ns = [(b + c, (b, c)) for b, c in itertools.combinations(L, 2)]
    done = set()
    try:
        for l in open(out): j = json.loads(l); done.add((j['N'], tuple(j['fix']), j['A'], j['E']))
    except FileNotFoundError:
        pass
    sqf = lambda n: bool(pari.issquarefree(n))
    cbf = lambda n: all(int(e) < 3 for e in pari.factor(n)[1]) if n > 1 else True
    f = open(out, 'a')
    for N, fix in sorted(Ns):
        for A in range(1, 10**6):
            if A ** 3 * N > KMAX: break
            if not sqf(A): continue
            for Ee in range(1, 10**6):
                if A ** 3 * Ee ** 2 * N > KMAX: break
                if not cbf(Ee) or (N, fix, A, Ee) in done: continue
                k = -A ** 3 * Ee ** 2 * N
                P = points(k)
                rec = dict(N=N, fix=list(fix), A=A, E=Ee, k=k)
                if P is None: rec['st'] = 'undecided'
                else:
                    rec['st'] = 'done'; rec['npts'] = len(P); sols = []
                    for X, Y in P:
                        if X % (A * Ee) or Y % (Ee * A * A): continue
                        z, x = X // (A * Ee), Y // (Ee * A * A)
                        a, e = A * x * x, Ee * z ** 3
                        assert e - a == N
                        if a > 1 and rpow(a, r) and rpow(e, r) and math.gcd(a, *fix, e) == 1 and a not in fix:
                            sols.append([str(a), str(e)]); print('HIT', r, fix, a, e, flush=True)
                    if sols: rec['hits'] = sols
                f.write(json.dumps(rec) + '\n'); f.flush()


if __name__ == '__main__':
    main()
